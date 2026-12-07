import sys
from pathlib import Path
import numpy as np
import pytest
scripts=Path(__file__).resolve().parents[1]/'scripts'
if scripts.is_dir():sys.path.insert(0,str(scripts))
import benchmark_parsec_population as p


def test_imf_integral_constant_flux():
    w,gap=p.quadrature([.1,.2,.5],[0,2,5],[1,1,3],[0,0,1])
    np.testing.assert_allclose(w,[1,2.5,1.5]);assert gap==0 and w.sum()==5


def test_dark_gap_not_bridged():
    w,gap=p.quadrature([1,2,3,4,5],[0,1,2,3,4],[8,8,9,8,8],[1,1,-9.999,1,1])
    np.testing.assert_allclose(w,[.5,.5,0,.5,.5]);assert gap==2


def test_reject_nonmonotone():
    with pytest.raises(ValueError):p.quadrature([1,2,3],[0,2,1],[1,1,1],[0,0,0])


def test_cmd_header(tmp_path):
    f=tmp_path/'cmd.dat';f.write_text('# Zini logAge Mini int_IMF label logL gmag rmag\n.001 10 .1 0 1 -2 8 7\n.001 10 .2 1 1 -1 6 5\n')
    d=p.read_cmd(f,['gmag','rmag']);assert d.shape==(2,8)
    with pytest.raises(ValueError):p.read_cmd(f,['gmag','imag'])
