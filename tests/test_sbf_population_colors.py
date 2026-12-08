import numpy as np
import pytest
from lsbpipe.photometry.sbf_population_colors import color_bounds,light_fraction_bounds,color_constraints


def test_mixture_color_and_witness():
    s=np.array([[1.,1.,2.,1.],[.5,1.,1.,1.]])
    c=color_bounds(s,0,1)
    np.testing.assert_allclose(c['range_mag'],[0.,-2.5*np.log10(.5)],atol=1e-10)
    np.testing.assert_allclose(c['red_light_weights'],[[1,0],[0,1]],atol=1e-10)
    c=color_bounds(s,0,1,colors=[(2,3,-2.5*np.log10(1.5),-2.5*np.log10(1.5))])
    np.testing.assert_allclose(c['range_mag'],-2.5*np.log10(.75),atol=1e-10)
    np.testing.assert_allclose(c['red_light_weights'],.5,atol=1e-10)


def test_infeasible_and_light_fraction():
    s=np.array([[1.,1.,2.],[.5,1.,1.]])
    assert not color_bounds(s,0,1,colors=[(0,1,1.,2.)])['feasible']
    frac=light_fraction_bounds(s,2,np.array([False,True]),colors=[(0,1,-2.5*np.log10(.75),-2.5*np.log10(.75))])
    np.testing.assert_allclose(frac['range_fraction'],[1/3,1/3],atol=1e-10)
    c=color_bounds(s,0,1,fractions=[(2,np.array([False,True]),1/3,1/3)])
    np.testing.assert_allclose(c['range_mag'],-2.5*np.log10(.75),atol=1e-10)


def test_scale_invariance_and_invalid():
    s=np.array([[1.,1.,2.],[.5,1.,1.]])
    kw=dict(colors=[(0,1,.1,.6)],fractions=[(2,np.array([False,True]),.2,.8)])
    a=color_bounds(s,0,1,**kw);b=color_bounds(s*np.array([.01,100.])[:,None],0,1,**kw)
    np.testing.assert_allclose(a['range_mag'],b['range_mag'],atol=1e-10)
    with pytest.raises(ValueError):color_bounds([[0,1]],0,1)
    with pytest.raises(ValueError):color_constraints(s,[(0,1,1,0)])
    with pytest.raises(ValueError):light_fraction_bounds(s,2,[0,1])
