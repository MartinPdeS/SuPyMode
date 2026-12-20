"""Verify slice refinement, archive replay, and power against a dense sweep."""

from dataclasses import replace
import numpy
import pytest

if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))

from SuPyMode.grid import FiniteDifference
from SuPyMode import (
    Boundaries,
    BoundaryValue,
    CrossSection,
    DomainAlignment,
    ModeSet,
    ModeSolver,
    Taper,
    ureg,
)


@pytest.fixture(scope="module")
def fiber_taper():
    """Build a taper with appreciable transfer between radial modes."""
    section = CrossSection(
        background_index=1.4444,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.BOTTOM,
    )
    section.add_fiber(name="test_multimode_fiber", clad_refractive_index=1.4444)
    taper = Taper(
        initial_radius=62.5 * ureg.micrometer,
        symmetric=False,
        add_end_of_taper_section=False,
    )
    taper.add_taper_segment(
        alpha=0.1,
        initial_heating_length=100 * ureg.micrometer,
        stretching_length=180 * ureg.micrometer,
    )
    taper.initialize()
    solver = ModeSolver(
        cross_section=section,
        wavelength=1550 * ureg.nanometer,
        grid=FiniteDifference(resolution=55),
        boundaries=[
            Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)
        ],
        n_modes=4,
        n_extra_candidates=4,
        inverse_taper_ratio_end=float(taper.itr_list.min()),
    )
    return solver, taper


@pytest.fixture(scope="module")
def adaptive_modes(fiber_taper):
    """Reuse the default adaptive solve across accuracy and archive checks."""
    solver, _ = fiber_taper
    return solver.solve()


def test_adaptive_power_agrees_with_dense_linear(fiber_taper, adaptive_modes):
    """Resolve a nonuniform grid with fewer probes and match dense modal powers."""
    solver, taper = fiber_taper
    linear = replace(solver, slice_algorithm="linear", n_slices=257).solve()
    settings = adaptive_modes.solve_settings
    assert settings["slice_algorithm"] == "adaptive"
    assert not settings["adaptive_unresolved_intervals"]
    assert (
        settings["n_slices"]
        < settings["retained_slices"]
        < settings["eigensolver_calls"]
    )
    assert settings["eigensolver_calls"] < linear.solve_settings["eigensolver_calls"]
    grid = adaptive_modes.model_parameters.itr_list
    assert len(grid) == settings["retained_slices"]
    assert (grid[0], grid[-1]) == (
        solver.inverse_taper_ratio_start,
        solver.inverse_taper_ratio_end,
    )
    assert numpy.all(numpy.diff(grid) < 0)
    assert numpy.ptp(numpy.diff(grid)) > 1e-3
    numpy.testing.assert_allclose(
        linear.model_parameters.itr_list,
        numpy.linspace(grid[0], grid[-1], 257),
        rtol=0,
        atol=1e-15,
    )
    adaptive_transfer = adaptive_modes.transfer_matrix(taper=taper)
    linear_transfer = linear.transfer_matrix(taper=taper)
    input_labels = [channel.label for channel in linear_transfer.input_modes]
    output_labels = [channel.label for channel in linear_transfer.output_modes]
    assert [channel.label for channel in adaptive_transfer.input_modes] == input_labels
    assert [
        channel.label for channel in adaptive_transfer.output_modes
    ] == output_labels
    lp01 = input_labels.index("LP01")
    lp02 = output_labels.index("LP02")
    assert linear_transfer.power[lp02, lp01] > 0.1
    numpy.testing.assert_allclose(
        adaptive_transfer.power, linear_transfer.power, atol=1e-3, rtol=0
    )


def test_archive_preserves_nonuniform_fields(tmp_path, adaptive_modes):
    """Replay the exact grid and interpolate fields from the bounding slices."""
    filename = adaptive_modes.save(filename=tmp_path / "adaptive.npz")
    restored = ModeSet.load(filename=filename)
    grid = adaptive_modes.model_parameters.itr_list
    numpy.testing.assert_array_equal(restored.model_parameters.itr_list, grid)
    assert restored.solve_settings == adaptive_modes.solve_settings
    numpy.testing.assert_array_equal(restored[0].fields, adaptive_modes[0].fields)

    index = int(numpy.argmin(numpy.abs(numpy.diff(grid))))
    shape = restored.model_parameters.mesh.shape
    first = restored[0].fields[:, index].reshape(shape)
    second = restored[0].fields[:, index + 1].reshape(shape)
    numpy.testing.assert_allclose(
        restored[0].get_field_interpolation(itr=grid[index]),
        first,
        rtol=1e-10,
        atol=1e-8,
    )
    numpy.testing.assert_allclose(
        restored[0].get_field_interpolation(itr=0.5 * (grid[index] + grid[index + 1])),
        0.5 * (first + second),
        rtol=1e-10,
        atol=1e-8,
    )


def test_budget_applies_to_every_boundary(fiber_taper, tmp_path, caplog):
    """Keep both sectors on a shared grid and report intervals without probes."""
    solver, _ = fiber_taper
    bounded = replace(
        solver,
        boundaries=(
            *solver.boundaries,
            Boundaries(right=BoundaryValue.ANTI_SYMMETRIC, top=BoundaryValue.SYMMETRIC),
        ),
        adaptive_max_slices=solver.n_slices,
        inverse_taper_ratio_start=solver.inverse_taper_ratio_end,
        inverse_taper_ratio_end=solver.inverse_taper_ratio_start,
    )
    result = bounded.solve()
    settings = result.solve_settings
    assert settings["eigensolver_calls"] == bounded.n_slices * len(bounded.boundaries)
    assert settings["retained_slices"] == bounded.n_slices
    assert len(settings["adaptive_unresolved_intervals"]) == bounded.n_slices - 1
    assert "intervals unchecked or above tolerance" in caplog.text
    assert {mode.solver_number for mode in result} == {0, 1}
    grid = result.model_parameters.itr_list
    assert numpy.all(numpy.diff(grid) > 0)
    for mode in result:
        numpy.testing.assert_array_equal(mode.itr_list(), grid)
    restored = ModeSet.load(filename=result.save(filename=tmp_path / "bounded.npz"))
    assert restored.solve_settings == settings


def test_slice_settings_validate_algorithm_and_units(fiber_taper):
    """Reject unknown algorithms and propagation tolerances without inverse-length units."""
    solver, _ = fiber_taper
    with pytest.raises(ValueError, match="slice_algorithm"):
        replace(solver, slice_algorithm="cubic")
    with pytest.raises((TypeError, ValueError), match="adaptive_beta_tolerance"):
        replace(solver, adaptive_beta_tolerance=50)
    assert replace(solver, slice_algorithm="linear", n_slices=None).n_slices == 500
