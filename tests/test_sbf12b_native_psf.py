import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from benchmark_bk5n_sbf12b_native_psf import native_kernels,compare_fit
from benchmark_bk5n_sbf05a_joint import estimator


def test_native_kernel_bytes_preserved():
    k=np.array([[0.,.1,0.],[.1,.6,.1],[0.,.1,0.]],dtype=np.float32)
    out,meta=native_kernels({'target_g_psf_kernel':k,'target_r_psf_kernel':k.copy()})
    np.testing.assert_array_equal(out[0],k)
    assert out[0].dtype==k.dtype
    assert meta[0]['array_bytes_sha256']==meta[1]['array_bytes_sha256']
    with pytest.raises(ValueError):
        native_kernels({'target_g_psf_kernel':k*2,'target_r_psf_kernel':k})


def test_recovery_diagnostic_on_interior_synthetic_fit():
    rng=np.random.default_rng(12)
    e=np.tile([1.,.4,.1],(3,1));noise=np.full((3,3),.1)
    samples=rng.normal(size=(64,9))*.001
    truth=np.array([.003,.012,.0045]);obs=noise+e*truth[:,None]
    test=np.stack([obs,obs+e*.0001])
    detail={};fit,C=estimator(e,noise,samples,.1,False,evidence=detail)
    u,chi=fit(obs,False)
    ref=dict(unconstrained=u,physical=u,chi2_unconstrained=chi,
        validation_unconstrained_mean=np.mean([fit(y,False)[0] for y in test],0),
        covariance_condition=np.linalg.cond(C))
    r=compare_fit(detail,obs,test,noise,ref)
    assert r['signed_match'] and r['physical_match']
    assert r['signed_objective_match'] and r['signed_holdout_mean_match']
    assert detail['physical'].shape==(3,3)
