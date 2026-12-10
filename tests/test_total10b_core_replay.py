"""Synthetic receipt comparator tests, not historical receipt validation."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest


def load_replay():
    path = Path(__file__).resolve().parents[1] / "scripts" / "replay_total10b_core.py"
    spec = importlib.util.spec_from_file_location("total10b_core_replay_test",path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fixture_row():
    rng = np.random.default_rng(10)
    L = rng.normal(size=(16,40))
    D = np.eye(40)[:20]
    variance = np.ones(20)
    A = rng.normal(size=(10,20))*.01
    B = rng.normal(size=(16,10))
    P = B@A
    V = L@L.T
    W = L@D.T
    cross = W@P.T
    white = (L-P@D)@(L-P@D).T
    row = dict(status="CONDITIONAL_NOT_CALIBRATED",
        raw_fitdata_cross_white=W, correction_parameter_jacobian=B,
        aperture_group_counts=np.zeros_like(W),
        covariance_nMgy2=dict(raw_white=V,fitted_correction_white=P@P.T,
                              raw_correction_cross_white=cross,corrected_white=white),
        summary=dict(corrected_white=dict(flux_sd_nMgy=np.sqrt(np.diag(white)).reshape(8,2))))
    return row,A,variance


def test_white_receipt_replay_pixel_oracle():
    row,A,v = fixture_row()
    result = load_replay().compare_support(row,A,v)
    assert max(result["max_abs_covariance_delta_nMgy2"].values()) < 1e-12


def test_white_receipt_replay_vetoes_altered_covariance():
    row,A,v = fixture_row()
    row["covariance_nMgy2"]["corrected_white"][0,0] += .001
    with pytest.raises(AssertionError):
        load_replay().compare_support(row,A,v)


def load_native_replay():
    import sys
    path = Path(__file__).resolve().parents[1] / "scripts" / "replay_total10ab_native_core.py"
    spec = importlib.util.spec_from_file_location("native_total10ab_replay_test",path)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    return module


def test_native_total10ab_parent_resolution_by_bytes(tmp_path):
    module = load_native_replay()
    a = tmp_path/"renamed.zip"
    a.write_bytes(b"original")
    b = tmp_path/"download-report.json"
    b.write_bytes(b"snapshot")
    required = {"archive":module.file_sha(a),"download":module.file_sha(b)}
    assert module.resolve_parents(tmp_path,required)=={"archive":a,"download":b}
    a.write_bytes(b"changed")
    with pytest.raises(ValueError,match="Missing exact frozen parents"):
        module.resolve_parents(tmp_path,required)


def test_native_total10ab_comparator_rejects_shape_and_changed_values():
    module = load_native_replay()
    errors = {}
    module.compare_arrays([1.,2.],[1.,2.],"V",errors)
    assert errors=={"V":0.}
    with pytest.raises(ValueError,match="Shape"):
        module.compare_arrays([[1.,2.]],[1.,2.],"V",errors)
    with pytest.raises(AssertionError):
        module.compare_arrays([1.,2.01],[1.,2.],"V",errors)


def test_native_total10ab_score_audit_preserves_strict_threshold():
    module = load_native_replay()
    old = np.array([-.10343319319285436,.0011502904575532798,1.])
    new = np.array([-.10343333685603469,.0011502788550613115,1.])
    audit = module.difference_audit(new,old,rtol=1e-6,atol=1e-8)
    assert audit["n"]==3 and audit["violations"]==2
    assert audit["max_tolerance_ratio"]>1
    assert audit["max_abs"]==pytest.approx(abs(new[0]-old[0]))
    assert module.difference_audit(old,old,rtol=1e-6,atol=1e-8)["violations"]==0
    with pytest.raises(ValueError):
        module.difference_audit([np.nan],[0.],rtol=1e-6,atol=1e-8)
    with pytest.raises(ValueError):
        module.difference_audit([[1.]],[1.],rtol=1e-6,atol=1e-8)


def test_native_total10c_tree_comparator_discrete_and_numeric():
    import sys
    path = Path(__file__).resolve().parents[1]/"scripts"/"replay_total10c_native_core.py"
    spec = importlib.util.spec_from_file_location("total10c_native_test",path)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    stats = dict(float_values=0,discrete_values=0,max_abs=0.)
    ref = dict(a=[1.,None,False],b=np.array([1,2]))
    module.compare_tree(dict(a=[1.,None,False],b=[1,2]),ref,"test",stats,exact=True)
    assert stats==dict(float_values=1,discrete_values=4,max_abs=0.)
    with pytest.raises(AssertionError):
        module.compare_tree([True],[1],"test",stats)
    with pytest.raises(AssertionError):
        module.compare_tree([1.00001],[1.],"test",stats)
    with pytest.raises(ValueError):
        module.compare_tree([np.nan],[1.],"test",stats)
    with pytest.raises(ValueError):
        module.compare_tree(dict(a=1),dict(b=1),"test",stats)


def test_native_total10c_upstream_audit_keeps_discrete_and_numeric_gates():
    import sys
    path = Path(__file__).resolve().parents[1]/"scripts"/"replay_total10c_native_core.py"
    spec = importlib.util.spec_from_file_location("total10c_upstream_test",path)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    old = {k:[1.,2] for k in module.UPSTREAM_10B+module.UPSTREAM_10A}
    new = {**old,"compact_response": [8.434376628191191e-10,2]}
    old["compact_response"] = [8.434376627487978e-10,2]
    audit = module.audit_upstream(new,old,old)
    assert audit["compact_response"]["nonzero_float_values"]==1
    assert audit["compact_response"]["max_abs"]==pytest.approx(
        abs(new["compact_response"][0]-old["compact_response"][0]),rel=1e-12,abs=0.)
    assert audit["compact_response"]["max_abs_path"]=="compact_response/0"
    with pytest.raises(AssertionError):
        module.audit_upstream({**new,"counts":[1.,3]},old,old)
    with pytest.raises(AssertionError):
        module.audit_upstream({**new,"compact_response":[1.,2]},old,old)


def test_native_total10d_historical_audit_preserves_numeric_and_discrete_gates():
    import sys
    path = Path(__file__).resolve().parents[1]/"scripts"/"replay_total10d_native_core.py"
    spec = importlib.util.spec_from_file_location("total10d_native_test",path)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    stats = dict(float_values=0,discrete_values=0,violations=0)
    fields = {}
    ref = dict(parameters=[1.,2.],status="DIAGNOSTIC_NOT_ADOPTED",count=2)
    got = dict(parameters=np.array([1.+1e-12,2.+1e-6]),status=ref["status"],count=2)
    module.audit_history(got,ref,"test",stats,fields)
    assert stats==dict(float_values=2,discrete_values=2,violations=1)
    assert fields["parameters"]["violations"]==1
    assert fields["parameters"]["worst_path"]=="test/parameters/1"
    with pytest.raises(AssertionError):
        module.audit_history(dict(got,count=3),ref,"test",stats,fields)
    with pytest.raises(ValueError):
        module.audit_history(dict(got,parameters=[np.nan,2.]),ref,"test",stats,fields)
    with pytest.raises(ValueError):
        module.audit_history(dict(got,parameters=[1.]),ref,"test",stats,fields)


def test_native_total10e_case_census():
    import sys
    path = Path(__file__).resolve().parents[1]/"scripts"/"replay_total10e_native_core.py"
    spec = importlib.util.spec_from_file_location("total10e_native_test",path)
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    assert len(set(module.CASES))==18
    assert module.case_at(0)==("elliptical_exp:outer_profile:constant","all","model")
    assert module.case_at(17)==("elliptical_dev:outer_profile:constant",
                                "catalogue_complement","symmetry_then_model")
    with pytest.raises(ValueError):
        module.case_at(18)
    with pytest.raises(ValueError):
        module.case_at(-1)


def test_native_total10f_replay_import_and_frozen_archive():
    import sys
    path=Path(__file__).resolve().parents[1]/"scripts"/"replay_total10f_native_core.py"
    spec=importlib.util.spec_from_file_location("total10f_native_test",path)
    module=importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    assert module.ARCHIVE_SHA=="82e303ff375228c8e91a6bde8de4f5e17a6f17a9cb681ac8070b8b76ab50cd41"
    assert module.RTOL==1e-10 and module.ATOL==1e-12
