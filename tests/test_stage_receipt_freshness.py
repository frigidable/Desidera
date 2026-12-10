"""CORE-01c: diagnostic freshness never implies scientific adoption."""
from hashlib import sha256
import copy
import pytest

from lsbpipe.photometry.workflow_dependencies import (
    STAGE_ORDER, DEPENDENCIES, invalidated_descendants,
    make_diagnostic_stage_receipt, inspect_diagnostic_stage_receipts,
    inspect_empirical_psf_coverage,
)


def digest(s):
    return sha256(s.encode()).hexdigest()


SCOPE = "project1/dr11/north/1508p682/z"
RECIPES = {s:digest("recipe:"+s) for s in STAGE_ORDER}


def build(receipts, stage, *, recipe=None, artifact=None):
    receipts[stage] = make_diagnostic_stage_receipt(
        stage=stage, scope_id=SCOPE,
        recipe_sha256=recipe or RECIPES[stage],
        artifact_sha256=artifact or digest("artifact:"+stage),
        dependency_receipts={p:receipts[p]["receipt_sha256"] for p in DEPENDENCIES[stage]})


@pytest.fixture
def complete():
    receipts = {}
    for stage in STAGE_ORDER:
        build(receipts, stage)
    return receipts


def inspect(receipts, recipes=None):
    return inspect_diagnostic_stage_receipts(
        scope_id=SCOPE, expected_recipe_keys=RECIPES if recipes is None else recipes,
        receipts=receipts)


def test_current_diagnostics_do_not_approve_science(complete):
    before = copy.deepcopy(complete)
    report = inspect(complete)
    assert report["all_diagnostic_receipts_current"]
    assert report["artifact_bytes_verified"] is False
    assert report["scientific_photometry_authorized"] is False
    assert report["science_adopted"] is False
    assert complete == before
    # Current diagnostic PSF is still insufficient for the existing gate.
    assert not inspect_empirical_psf_coverage(
        {"z":"legacy/dr11/north/1508p682/z"},
        {"z":complete["psf_reconstruction"]})["ready"]


@pytest.mark.parametrize("stage", STAGE_ORDER)
def test_recipe_change_invalidates_exact_descendants(complete, stage):
    recipes = dict(RECIPES)
    recipes[stage] = digest("changed recipe")
    report = inspect(complete, recipes)
    stale = {s for s,v in report["stages"].items() if v["status"]=="STALE"}
    assert stale == {stage, *invalidated_descendants([stage])}
    assert "RECIPE_CHANGED" in report["stages"][stage]["reasons"]


@pytest.mark.parametrize("stage", ["data_preparation", "manual_mask_draft",
                                   "psf_reconstruction", "sky_reconstruction"])
def test_new_parent_artifact_invalidates_descendants(complete, stage):
    build(complete, stage, artifact=digest("new artifact"))
    report = inspect(complete)
    stale = {s for s,v in report["stages"].items() if v["status"]=="STALE"}
    assert stale == set(invalidated_descendants([stage]))
    assert report["stages"][stage]["status"] == "CURRENT_DIAGNOSTIC"


def test_rebuild_manual_mask_descendants_only(complete):
    recipes = dict(RECIPES)
    recipes["manual_mask_draft"] = digest("manual edit")
    build(complete, "manual_mask_draft", recipe=recipes["manual_mask_draft"])
    for stage in invalidated_descendants(["manual_mask_draft"]):
        build(complete, stage)
    assert inspect(complete, recipes)["all_diagnostic_receipts_current"]


def test_missing_psf_propagates_staleness(complete):
    complete.pop("psf_reconstruction")
    report = inspect(complete)
    assert report["stages"]["psf_reconstruction"]["status"] == "MISSING"
    assert report["stages"]["psf_star_selection"]["status"] == "CURRENT_DIAGNOSTIC"
    assert report["stages"]["galaxy_photometry"]["status"] == "STALE"


@pytest.mark.parametrize("field,value", [
    ("artifact_sha256", "0"*64),
    ("receipt_sha256", "0"*64),
    ("scope_id", "other/project"),
    ("stage", "preliminary_sky"),
    ("science_adopted", True),
    ("science_adopted", 0),
    ("status", "SCIENCE_VALIDATED"),
    ("dependency_receipts", {}),
])
def test_invalid_receipt_cannot_be_current(complete, field, value):
    complete["psf_reconstruction"][field] = value
    report = inspect(complete)
    assert report["stages"]["psf_reconstruction"]["status"] == "INVALID_RECEIPT"
    assert report["stages"]["galaxy_photometry"]["status"] == "STALE"


def test_invalid_configuration_rejected(complete):
    with pytest.raises(ValueError, match="Exact recipe map"):
        inspect(complete, {})
    with pytest.raises(ValueError, match="Unknown receipt stages"):
        inspect(dict(complete, unknown={}))
    with pytest.raises(ValueError, match="Exact immediate dependency map"):
        make_diagnostic_stage_receipt(
            stage="psf_reconstruction", scope_id=SCOPE,
            recipe_sha256=digest("r"), artifact_sha256=digest("a"),
            dependency_receipts={})


def test_receipt_key_independent_of_mapping_order(complete):
    stage = "galaxy_photometry"
    rec = complete[stage]
    rebuilt = make_diagnostic_stage_receipt(
        stage=stage, scope_id=SCOPE, recipe_sha256=rec["recipe_sha256"],
        artifact_sha256=rec["artifact_sha256"],
        dependency_receipts=dict(reversed(list(rec["dependency_receipts"].items()))))
    assert rebuilt == rec
