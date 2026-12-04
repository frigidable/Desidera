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
