"""Verify weak mode matches from a real tapered-fiber solve."""

from copy import copy
import numpy
import pytest

if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))

from SuPyMode.workflow import (
    Boundaries,
    BoundaryValue,
    DomainAlignment,
    Workflow,
    fiber_loader,
)


def test_weak_mode_matches_identify_returned_modes():
    """Match diagnostics to adjacent fields across boundary solves and sorting."""
    fiber = fiber_loader.load_fiber("test_multimode_fiber", clad_refractive_index=1.4444, remove_cladding=False)
    workflow = Workflow(
        fiber_list=[fiber],
        wavelength=1.55e-6,
        resolution=40,
        background_index=1.4444,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.BOTTOM,
        boundaries=[
            Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
            Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.ANTI_SYMMETRIC),
        ],
        n_sorted_mode=2,
        n_added_mode=2,
        n_step=3,
        itr_final=0.6,
        debug_mode=0,
    )
    result = workflow.solve()
    expected = {}
    for solver_number in range(2):
        modes = [mode for mode in result if mode.solver_number == solver_number]
        overlaps, _ = result.tracking_overlaps(modes=modes)
        for mode_index, slice_index in zip(*numpy.nonzero(overlaps < 0.5), strict=True):
            expected[modes[mode_index].ID, slice_index] = overlaps[mode_index, slice_index]

    assert {mode_id[1] for mode_id, _ in expected} == {0, 1}
    matches = result.weak_mode_matches
    assert len(matches) == len(expected)
    assert {(match.mode.ID, match.slice_index) for match in matches} == expected.keys()
    for match in matches:
        assert match.inverse_taper_ratio == result.model_parameters.itr_list[match.slice_index]
        assert match.overlap == pytest.approx(expected[match.mode.ID, match.slice_index])

    result.sort_modes(sorting_method="symmetry+beta")
    copied_result = copy(result)
    assert copied_result.weak_mode_matches == matches
    for match in matches:
        assert match.mode is result[match.mode.mode_number]

    workflow.run_solver()
    assert len(workflow.superset.weak_mode_matches) == len(matches)
    assert result.weak_mode_matches == matches
