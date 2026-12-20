"""Verify weak mode matches from a real tapered-fiber solve."""

from copy import copy
import numpy
import pytest

if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))

from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import Boundaries, BoundaryValue, DomainAlignment, ModeSolver, CrossSection
from FiberFusing.fiber import FiberLoader

fiber_loader = FiberLoader()


def test_weak_mode_matches_identify_returned_modes():
    """Match diagnostics to adjacent fields across boundary solves and sorting."""
    fiber = fiber_loader.load_fiber("test_multimode_fiber", clad_refractive_index=1.4444, remove_cladding=False)
    workflow = ModeSolver(
        cross_section=CrossSection(
            fibers=[fiber],
            background_index=1.4444,
            x_bounds=DomainAlignment.LEFT,
            y_bounds=DomainAlignment.BOTTOM,
        ),
        wavelength=1550 * ureg.nanometer,
        grid=FiniteDifference(resolution=40),
        boundaries=[
            Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
            Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.ANTI_SYMMETRIC),
        ],
        n_modes=2,
        n_extra_candidates=2,
        slice_algorithm="linear",
        n_slices=3,
        inverse_taper_ratio_end=0.6,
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

    fresh_result = workflow.solve()
    assert len(fresh_result.weak_mode_matches) == len(matches)
    assert result.weak_mode_matches == matches
