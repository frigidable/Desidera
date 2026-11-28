import numpy as np
import pytest
from lsbpipe.photometry.aperture_transfer import select_translations


def test_translation_uses_geometry_and_per_ring_retention():
    t=np.array([[0,0,-1],[1,1,1]],dtype=int)
    g=np.ones((8,10),dtype=bool)
    s=g.copy()
    s[1,1]=False
    out=select_translations(t,g,s,stride=1,buffer_pixels=1,min_fraction=1,max_folds=10)
    assert (1,1) not in out["selected"]
    assert out["n_candidates"]>0
    boxes=out["selected"]
    assert all(abs(x-u)>=5 or abs(y-v)>=4 for i,(x,y) in enumerate(boxes)
               for u,v in boxes[i+1:])


def test_translation_refuses_geometric_guard_even_if_retention_allowed():
    t=np.array([[0,0],[1,1]],dtype=int)
    g=np.ones((4,4),dtype=bool)
    g[1,1]=False
    assert select_translations(t,g,g,stride=1,buffer_pixels=1,min_fraction=.5)["n_candidates"]==0


def test_translation_reports_no_possible_area_and_rejects_inconsistent_masks():
    t=np.zeros((5,5),dtype=int)
    g=np.ones((5,5),dtype=bool)
    assert select_translations(t,g,g,buffer_pixels=1)=={"n_candidates":0,"selected":[]}
    with pytest.raises(ValueError):
        select_translations(t,~g,g)
