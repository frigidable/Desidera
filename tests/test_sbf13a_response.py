import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf13a_response as s


def test_stationary_psd_delta_and_asymmetric_rejection():
    k=np.zeros((3,3));k[1,1]=1
    np.testing.assert_array_equal(s.stationary_psd([k,k]),np.ones((3,512,512)))
    k[1,1]=0;k[0,0]=1
    with pytest.raises(ValueError):s.stationary_psd([k,k])


def test_exact_and_orthogonal_response_geometry():
    q=np.eye(24);X=q[:,:4];C=np.eye(24)
    U=np.column_stack([q[:,0],q[:,4],q[:,5],q[:,6],q[:,7]])
    r=s.geometry(X,C,U)
    np.testing.assert_allclose(r['nuisance_residual_fraction'],[0,1,1,1,1])
    np.testing.assert_allclose(r['source_stellar_principal_angles_deg'],[0,90,90],atol=1e-6)
    np.testing.assert_allclose(r['signed_omitted_variable_map'],X.T@U,atol=1e-12)
    assert r['combined_rank']==8 and r['remaining_stellar_rank']==2
    assert r['combined_normalized_condition'] is None


def test_white_projected_expectation_and_psf_response():
    from benchmark_bk5n_sbf05a_joint import expected_pair
    from benchmark_bk5n_sbf04h_masks import radial
    rng=np.random.default_rng(13);m=np.zeros((512,512),bool)
    m[100:200,110:210]=rng.random((100,100))>.2
    a=np.ones((512,512));n=m.sum()
    direct=radial(1-abs(s.fft2(m.astype(float)))**2/n**2)
    np.testing.assert_allclose(expected_pair(a,a,m,a),direct,rtol=1e-12,atol=1e-12)
