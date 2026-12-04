"""Archive comparator gates for the native spatial core replay."""
import importlib.util
from pathlib import Path

import pytest


def load_replay():
    path = Path(__file__).resolve().parents[1] / "scripts" / "replay_spatial_core.py"
    spec = importlib.util.spec_from_file_location("spatial_core_replay_test",path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_archive_comparison_tolerates_only_declared_optimizer_fields():
    compare = load_replay().compare_archive
    old = dict(status="INTERIOR_FULL_RANK",counts=[1,2],value=[1.0,-.3],
               nfev=4,message="old")
    new = dict(old,value=[1.0000001,-.30000001],nfev=9,message="new")
    compare(new,old)
    for changed in (dict(new,status="BLOCKED"),dict(new,counts=[1,3]),
                    dict(new,value=[1.1,-.3]),dict(new,extra=True)):
        with pytest.raises(RuntimeError):
            compare(changed,old)


def test_archive_comparison_preserves_boolean_and_integer_types():
    compare = load_replay().compare_archive
    with pytest.raises(RuntimeError):
        compare(1,True)
    with pytest.raises(RuntimeError):
        compare(1.0,1)
    with pytest.raises(RuntimeError):
        compare(float("nan"),1.0)


def test_archive_audit_collects_all_float_violations_without_relaxing_gate():
    compare = load_replay().compare_archive
    audit = {}
    old = dict(raw_standardized_residuals=[[0.017453804544636027, 0.0]],
               recovered_parameters=[[.01, 30., 1.]],
               model_total_AB=[16.0, 15.0], status="INTERIOR_FULL_RANK")
    new = dict(old, raw_standardized_residuals=[[0.017453764252372845, 1e-6]],
               model_total_AB=[16.0000001,15.0])
    compare(new,old,audit=audit)
    assert audit["raw_standardized_residuals"]["n"] == 2
    assert audit["raw_standardized_residuals"]["violations"] == 2
    assert audit["raw_standardized_residuals"]["max_abs"] == pytest.approx(1e-6)
    assert audit["model_total_AB"]["violations"] == 0
    assert audit["recovered_parameters:Re"]["n"] == 1
    with pytest.raises(RuntimeError,match="numerical mismatch"):
        compare(new,old)
    with pytest.raises(RuntimeError,match="value mismatch"):
        compare(dict(new,status="BLOCKED"),old,audit={})
    with pytest.raises(RuntimeError,match="nonfinite"):
        compare(float("nan"),1.,audit={})
