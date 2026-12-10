import sys
from pathlib import Path
import json
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf13c_catalogue as s


def test_matched_census_and_red_subset():
    shape=(40,60)
    g={'invvar_nMgy2':np.ones(shape),'nexp':np.full(shape,3),'valid':np.ones(shape,bool),'owned':np.ones(shape,bool)}
    r={k:v.copy() for k,v in g.items()};r['nexp'][:,50:]=4
    lab,k,c=s.cell_keys(g,r,np.ones(shape,bool))
    assert c.tolist()==[2000,400]
    cat={'bx':np.array([1.,2.,51.,100.]),'by':np.ones(4),'brick_primary':np.ones(4,bool),
        'type':np.array(['PSF','EXP','PSF','PSF']),'flux_g':np.array([.1,1.,1.,1.]),
        'flux_r':np.ones(4),'flux_ivar_g':np.full(4,100.),'flux_ivar_r':np.full(4,100.)}
    v=s.catalogue(cat,lab,k,c,{'window_xyxy':[0,0,60,40],'pixel_area_arcsec2':.068644})
    a=s.compare(v,v)
    assert a['matched_cells']==1 and abs(a['coverage']-5/6)<1e-12
    assert sum(a['subsets']['all']['counts']['target'])==2
    assert sum(a['subsets']['all']['counts']['excess'])==0
    assert sum(a['subsets']['red_1p5_sn5']['counts']['target'])==1
    json.dumps(a,allow_nan=False)
