"""Independent checks of conditional joint SBF GLS evidence.

No calibrated likelihood or detection significance. The fit covariance is
conditional on fixed templates, noise prediction and a single fiducial
signal covariance; constrained parameter draws are not Gaussian errors.
"""
from __future__ import annotations

import numpy as np


def conditional_gls(design, covariance, observations, offset):
    """Return signed GLS estimates, objective, and conditional linear covariance.

    Observations: (..., n_spectral_bins); covariance: (n,n) SPD; design:
    (n,p), full column rank; offset: (n,). No clipping or PSD projection.
    """
    x, c, y, b = [np.asarray(v, dtype=float) for v in
                  (design, covariance, observations, offset)]
    if x.ndim != 2 or not x.size:
        raise ValueError("Nonempty two-dimensional design required")
    n, p = x.shape
    if n < p or c.shape != (n, n) or b.shape != (n,) or y.ndim < 1 or y.shape[-1] != n:
        raise ValueError("Incompatible GLS shapes")
    if not all(np.isfinite(v).all() for v in (x, c, y, b)):
        raise ValueError("Nonfinite GLS input")
    scale = np.max(abs(c))
    if scale <= 0 or not np.allclose(c / scale, c.T / scale, atol=1e-12, rtol=0):
        raise ValueError("Covariance must be symmetric positive definite")
    try:
        l = np.linalg.cholesky(.5 * c + .5 * c.T)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Covariance must be positive definite") from exc
    z = np.linalg.solve(l, x)
    norm = np.linalg.norm(z, axis=0)
    if np.any(norm <= 0) or not np.isfinite(norm).all():
        raise ValueError("Degenerate design column")
    u, s, vt = np.linalg.svd(z / norm, full_matrices=False)
    if s[-1] <= s[0] * max(n, p) * np.finfo(float).eps:
        raise ValueError("Rank-deficient design")
    inv = ((vt.T / s) @ u.T) / norm[:, None]
    v = np.linalg.solve(l, (y - b).reshape(-1, n).T)
    beta = inv @ v
    chi2 = np.sum((v - z @ beta)**2, axis=0)
    pcov = inv @ inv.T
    if not all(np.isfinite(a).all() for a in (beta, chi2, pcov)):
        raise ValueError("Nonfinite GLS result")
    return beta.T.reshape(y.shape[:-1] + (p,)), chi2.reshape(y.shape[:-1]), pcov


def audit_evidence(evidence, report):
    """Validate a V1 receipt against its JSON and replay signed GLS.

    Verifies exact row order/keys, sample split, template and design,
    covariance shrinkage, holdout summaries and signed estimates. Checks
    constrained objectives and feasibility, but does not independently
    re-optimize constrained solutions. The two bricks/configurations are
    dependent; no cross-brick covariance is inferred.
    """
    if evidence['schema'].item() != 'DESIDERA_SBF05A_EVIDENCE_V1':
        raise ValueError("Unknown joint evidence schema")
    if report['status'] != 'JOINT_CONDITIONAL_PSD_GLS_NOT_ADOPTED' or report['science_adopted'] or report['distance_measured']:
        raise ValueError("Unexpected science status")
    if list(evidence['channel_order']) != ['gg', 'rr', 'gr']:
        raise ValueError("Wrong channel order")
    half = int(evidence['training_draws'])
    if half < 2 or 2*half != report['draws_per_brick'] or len(report['rows']) != 16:
        raise ValueError("Unexpected sample/configuration census")
    def close(a, b):
        np.testing.assert_allclose(a, b, rtol=2e-8, atol=2e-11)
    hashes=list(evidence['input_sha256'])
    if len(hashes)!=2 or any(len(h)!=64 or any(ch not in '0123456789abcdef' for ch in h) for h in hashes):
        raise ValueError('Invalid source SHA256')
    if 'input_sha256' in report and hashes!=report['input_sha256']:
        raise ValueError('Input SHA256 mismatch')
    close(evidence['truth'], report['truth'])
    close(evidence['seed'], report['seed'])
    tm = evidence['templates']
    obs = evidence['observed']
    if tm.ndim != 4 or tm.shape[0] != report['templates'] or tm.shape[1:3] != (2,3) or obs.shape != tm.shape[1:]:
        raise ValueError("Unexpected spectral shape")
    bins=np.asarray(evidence['selected_bins'])
    if bins.shape!=(obs.shape[-1],) or bins.dtype.kind not in 'iu' or np.any(bins<0) or np.any(np.diff(bins)<=0):
        raise ValueError('Invalid selected bin indices')
    close(np.linalg.norm(tm[:len(tm)//2].mean(0)-tm[len(tm)//2:].mean(0),axis=-1)/
          np.linalg.norm(tm.mean(0),axis=-1),report['template_half_relative_difference'])
    expected_keys = [(b,d,s,int(f)) for b in range(2) for d in (0,2) for s in (.1,.3) for f in (False,True)]
    summaries = []
    for j, row in enumerate(report['rows']):
        key = (row['brick'],row['dilation'],row['shrink'],int(row['free_noise']))
        if key != expected_keys[j]:
            raise ValueError("Unexpected fit order")
        def get(name):
            return evidence[f'fit{j:02d}_{name}']
        close(get('key'), key)
        b,d,s,f = key
        i = d//2
        close(evidence['mask_pixels'][i],row['pixels'])
        mixed = evidence[f'brick{b}_mixed']
        null = evidence[f'brick{b}_null']
        pred = evidence[f'brick{b}_noise_prediction']
        if mixed.shape != (2*half,*obs.shape) or null.shape != mixed.shape or pred.shape != obs.shape:
            raise ValueError("Unexpected draw shape")
        if not all(np.isfinite(v).all() for v in (mixed,null,pred,tm,obs)):
            raise ValueError("Nonfinite spectral evidence")
        x = get('design')
        template = tm.mean(0)[i]
        expected = np.zeros((template.size,3+f))
        for k in range(3):
            expected[k*template.shape[1]:(k+1)*template.shape[1],k] = template[k]
        if f:
            expected[:,3] = pred[i].ravel()
        close(x,expected)
        close(get('parameter_scale'),[.01,.01,.01]+([1.] if f else []))
        raw = np.cov(mixed[:half,i].reshape(half,-1),rowvar=False)
        c = (1-s)*raw+s*np.diag(np.diag(raw))
        close(get('covariance_unshrunk'),raw)
        close(get('covariance'),c)
        close(np.linalg.cond(c),row['covariance_condition'])
        y = np.vstack([obs[i].ravel(),mixed[half:,i].reshape(half,-1)])
        u, chi2, pcov = conditional_gls(x,c,y,pred[i].ravel())
        close(get('linear_parameter_covariance'),pcov)
        close(u[0],row['unconstrained'])
        close(u[0],get('observed_unconstrained'))
        close(u[1:],get('validation_unconstrained'))
        close(chi2[0],row['chi2_unconstrained'])
        p = get('observed_physical')
        val = get('validation_physical')
        if p.shape != (3+f,) or val.shape != (half,3+f):
            raise ValueError("Unexpected fitted parameter shape")
        all_p = np.vstack([p,val])
        if not np.isfinite(all_p).all():
            raise ValueError("Nonfinite physical fit")
        # Match legacy solver's feasibility tolerance in scaled variables.
        v = all_p / get('parameter_scale')
        if (v[:,:3].min() < -1e-8 or
            np.any(v[:,0]*v[:,1]-v[:,2]**2 < -1e-7) or
            (f and v[:,3].min() < -1.-1e-8)):
            raise ValueError("Infeasible legacy physical fit")
        residual = y - pred[i].ravel() - all_p @ x.T
        objective = np.sum(np.linalg.solve(np.linalg.cholesky(c),residual.T)**2,axis=0)
        close(p,row['physical'])
        close(objective[0],row['chi2_physical'])
        if np.any(objective < chi2-2e-8*np.maximum(1,chi2)):
            raise ValueError("Physical objective below unconstrained minimum")
        close(val.mean(0),row['validation_mean'])
        close(u[1:].mean(0),row['validation_unconstrained_mean'])
        close(np.quantile(val,[.16,.84],axis=0),row['validation_q16_q84'])
        close(val.std(0,ddof=1),row['validation_sd'])
        summaries.append(dict(key=key,conditional_linear_covariance=pcov,
                              holdout_unconstrained_covariance=np.cov(u[1:],rowvar=False),
                              holdout_physical_covariance=np.cov(val,rowvar=False)))
    return dict(status='DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,
                covariance_calibrated=False,rows=summaries)
