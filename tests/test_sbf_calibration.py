import numpy as np
import pytest
from lsbpipe.photometry.sbf_calibration import (
    FIDUCIAL, draw_spectra, synthetic_design, truth_grid, run_calibration,
)


def test_grid_includes_one_null_and_valid_boundaries():
    grid=truth_grid()
    assert len(grid)==121 and len(truth_grid(True))==7
    assert sum(r==0 for r,_,_,_ in grid)==1
    for _,_,_,(g,r,c) in grid:
        assert g>=0 and r>=0 and c>=0 and c*c<=g*r+1e-15


def test_wishart_mean_and_covariance():
    e,b,m=synthetic_design()
    rng=np.random.default_rng(804)
    y=draw_spectra(rng,FIDUCIAL,e,b,m,30000)
    mean=b+e*FIDUCIAL[:,None]
    gg,rr,gr=mean[:,0]
    cov=np.array([[2*gg*gg,2*gr*gr,2*gg*gr],
                  [2*gr*gr,2*rr*rr,2*rr*gr],
                  [2*gg*gr,2*rr*gr,gg*rr+gr*gr]])/m[0]
    np.testing.assert_allclose(y.mean(0),mean,rtol=.025)
    np.testing.assert_allclose(np.cov(y[:,:,0],rowvar=False),cov,rtol=.10,atol=2e-7)
    assert np.all(y[:,0]*y[:,1]>=y[:,2]**2-1e-14)


def test_invalid_truth():
    e,b,m=synthetic_design()
    with pytest.raises(ValueError,match='Non-PSD'):
        draw_spectra(np.random.default_rng(1),[.001,.002,.003],e,b,m,32)


def test_pilot_uses_all_pairs_and_counts_failed_trials():
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
    from benchmark_bk5n_sbf05a_joint import estimator
    def instrumented(*args,**kwargs):
        fit,c=estimator(*args,**kwargs)
        # Deliberate failure, ensuring denominators are retained.
        def run(y,physical=True):
            if physical:
                raise ValueError('synthetic failure')
            return fit(y,physical)
        return run,c
    r=run_calibration(instrumented,draws=32,pilot=True)
    assert len(r['rows'])==56 and not r['science_adopted']
    for x in r['rows']:
        assert x['n_test']==32 and x['n_calibration']==32
        assert x['n_failed']==(32 if x['physical'] else 0)
        if not x['physical']:
            assert len(x['nominal_1sd_coverage'])==len(x['truth'])
