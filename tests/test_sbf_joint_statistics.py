import numpy as np
import pytest
from lsbpipe.photometry.sbf_joint_statistics import conditional_gls, audit_evidence


def test_gls_matches_direct_full_covariance():
    rng=np.random.default_rng(12)
    x=rng.normal(size=(12,3))
    a=rng.normal(size=(12,12)); c=a@a.T+np.eye(12)
    b=rng.normal(size=12); y=rng.normal(size=(9,12))
    beta,chi2,cov=conditional_gls(x,c,y,b)
    ci=np.linalg.inv(c); ref=np.linalg.inv(x.T@ci@x)
    np.testing.assert_allclose(cov,ref)
    np.testing.assert_allclose(beta,(ref@x.T@ci@(y-b).T).T)
    r=y-b-beta@x.T
    np.testing.assert_allclose(chi2,np.einsum('ij,jk,ik->i',r,ci,r))
    assert np.any(beta<0)


@pytest.mark.parametrize('x,c', [([[1,1],[2,2]],np.eye(2)), (np.eye(2),[[1,2],[2,1]]),
    (np.eye(2),[[1,.5],[0,1]]), (np.eye(2),[[1,0],[0,np.nan]])])
def test_invalid_gls(x,c):
    with pytest.raises(ValueError):
        conditional_gls(x,c,[1,2],[0,0])


def test_legacy_estimator_evidence_matches_signed_gls():
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
    from benchmark_bk5n_sbf05a_joint import estimator
    rng=np.random.default_rng(42)
    e=np.tile([1.,.4,.1],(3,1)); noise=np.tile([.1,.1,.1],(3,1))
    samples=rng.normal(size=(64,9))*.002
    # Use an interior truth here: this is an export invariance test, not a
    # platform-dependent legacy SLSQP convergence test. Boundary failures
    # are audited separately on paired draws by SBF10C.
    y=noise+e*np.array([.003,.012,.0045])[:,None]
    for free in (False,True):
        detail={}
        fit,c=estimator(e,noise,samples,.1,free,evidence=detail)
        old,_=estimator(e,noise,samples,.1,free)
        for physical in (False,True):
            u,chi=fit(y,physical); v,cv=old(y,physical)
            np.testing.assert_array_equal(u,v); assert chi==cv
        u,chi=fit(y,False)
        v,cv,pcov=conditional_gls(detail['design'],c,y.ravel(),noise.ravel())
        np.testing.assert_allclose(u,v,atol=1e-10);np.testing.assert_allclose(chi,cv,atol=1e-12)
        np.testing.assert_allclose(pcov,detail['linear_parameter_covariance'],rtol=1e-10,atol=1e-14)


def test_unknown_evidence_schema():
    with pytest.raises(ValueError,match='schema'):
        audit_evidence({'schema':np.array('wrong')},{})


def test_complete_conditional_receipt_and_corruption(tmp_path):
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
    from benchmark_bk5n_sbf05a_joint import estimator
    rng=np.random.default_rng(47)
    half=40
    truth=np.array([.003,.012,.0045])
    tm=rng.uniform(.4,1.,(16,2,3,8))
    e=tm.mean(0)
    obs=e*truth[None,:,None]+.01
    pixels=[19248,16925]
    ev=dict(schema=np.array('DESIDERA_SBF05A_EVIDENCE_V1'),
            channel_order=np.array(['gg','rr','gr']),truth=truth,
            seed=np.array(70501),training_draws=np.array(half),
            selected_bins=np.arange(2,10),mask_pixels=np.array(pixels),
            templates=tm,observed=obs,input_sha256=np.array(['a'*64,'b'*64]))
    report=dict(status='JOINT_CONDITIONAL_PSD_GLS_NOT_ADOPTED',
                science_adopted=False,distance_measured=False,
                draws_per_brick=2*half,templates=len(tm),seed=70501,
                truth=truth.tolist(),input_sha256=['a'*64,'b'*64],
                template_half_relative_difference=(np.linalg.norm(
                    tm[:8].mean(0)-tm[8:].mean(0),axis=-1)/np.linalg.norm(e,axis=-1)).tolist(),rows=[])
    for b in range(2):
        pred=np.full_like(obs,.01)
        mixed=obs+rng.normal(0,.0002,(2*half,*obs.shape))
        ev.update({f'brick{b}_mixed':mixed,f'brick{b}_null':mixed-e*truth[None,:,None],
                   f'brick{b}_noise_prediction':pred})
        for i in range(2):
            for shrink in (.1,.3):
                for free in (False,True):
                    detail={}
                    fit,c=estimator(e[i],pred[i],mixed[:half,i].reshape(half,-1),shrink,free,evidence=detail)
                    u,cu=fit(obs[i],False); p,cp=fit(obs[i])
                    vu=np.array([fit(y,False)[0] for y in mixed[half:,i]])
                    val=np.array([fit(y)[0] for y in mixed[half:,i]])
                    detail.update(key=np.array([b,2*i,shrink,int(free)]),
                                  observed_unconstrained=u,observed_physical=p,
                                  validation_unconstrained=vu,validation_physical=val)
                    ev.update({f"fit{len(report['rows']):02d}_{k}":v for k,v in detail.items()})
                    report['rows'].append(dict(brick=b,dilation=2*i,pixels=pixels[i],
                        shrink=shrink,free_noise=free,unconstrained=u,physical=p,
                        chi2_unconstrained=cu,chi2_physical=cp,
                        validation_mean=val.mean(0),validation_unconstrained_mean=vu.mean(0),
                        validation_q16_q84=np.quantile(val,[.16,.84],axis=0),
                        validation_sd=val.std(0,ddof=1),covariance_condition=np.linalg.cond(c)))
    path=tmp_path/'receipt.npz'
    np.savez_compressed(path,**ev)
    with np.load(path,allow_pickle=False) as receipt:
        result=audit_evidence(receipt,report)
    assert len(result['rows'])==16 and not result['covariance_calibrated']
    assert result['rows'][1]['conditional_linear_covariance'].shape==(4,4)
    bad=ev.copy()
    bad['fit00_covariance']=ev['fit00_covariance']*2
    with pytest.raises(AssertionError):
        audit_evidence(bad,report)
    bad=ev.copy()
    bad['input_sha256']=np.array(['c'*64,'b'*64])
    with pytest.raises(ValueError,match='SHA256'):
        audit_evidence(bad,report)
