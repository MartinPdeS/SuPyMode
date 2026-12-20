"""Accuracy and diagnostic checks for native triangle fields."""
from dataclasses import replace
import numpy as np
import pytest
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, Convergence, ModeSet, ModeSolver, ReducedBasis, Taper, ureg
from SuPyMode._adaptive import _Sample, _match
from SuPyMode._fem_mode import ElementBasis
from SuPyMode.grid import FiniteElement, FiniteDifference

OptiFEM = pytest.importorskip("OptiFEM")


@pytest.fixture
def solver():
    """Short sweep with physically sized elements."""
    bundle = FiberBundle.linear(fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
                                scale=0.15, pitch_scale=0.15, core_scale=0.15)
    grid = FiniteElement(resolution=21, minimum_element_size=1 * ureg.micrometer,
                         maximum_element_size=4 * ureg.micrometer, boundary_tolerance=10 * ureg.nanometer)
    return ModeSolver(cross_section=bundle, wavelength=1550 * ureg.nanometer, grid=grid,
                      boundaries=[Boundaries()], n_modes=2, n_extra_candidates=2, n_slices=9,
                      slice_algorithm="linear", inverse_taper_ratio_end=0.97, auto_label=False)


@pytest.mark.parametrize("order", [1, 2])
def test_interface_integral(order):
    """Integrate y squared along x = 1/2 for a permittivity jump of three."""
    points = np.array([[0, 0], [0.5, 0], [1, 0], [0, 1], [0.5, 1], [1, 1]])
    cells = np.array([[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4]])
    space = OptiFEM.FunctionSpace(points=points, cells=cells)
    if order == 2:
        space = space.quadratic()
    basis = ElementBasis(space=space, origin=np.zeros(2), permittivity=np.array([1., 1., 4., 4.]))
    y = space.points[:, 1]
    assert y @ (basis.dilation @ y) == pytest.approx(0.5)


def test_native_fields(solver, monkeypatch, tmp_path):
    """Changing display resolution leaves the solution and edge integrals intact."""
    def reject_sampling(*args, **kwargs):
        pytest.fail("Unexpected Cartesian projection")

    monkeypatch.setattr(OptiFEM.FunctionSpace, "sample_grid", reject_sampling)
    modes = solver.solve()
    other = replace(solver, grid=replace(solver.grid, resolution=36)).solve()
    restored = ModeSet.load(filename=modes.save(filename=tmp_path / "nodal.npz"))
    taper = Taper(initial_radius=10 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)
    taper.add_taper_segment(alpha=0.1, initial_heating_length=200 * ureg.micrometer, stretching_length=8 * ureg.micrometer)
    taper.initialize()
    propagation = restored.propagate(taper=taper, launch=restored[0], rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(propagation.total_power, 1, atol=1e-8, rtol=0)
    assert restored[0].field.get_norm(0) == pytest.approx(1)
    edges = np.diff(modes.grid.segments(), axis=1)
    assert np.linalg.norm(edges, axis=2).max() <= 4e-6 * (1 + 1e-10)
    for result in (modes, other, restored):
        np.testing.assert_array_equal(result.grid.points, modes.grid.points)
        first, second = result
        for position, ratio in enumerate(result.model_parameters.itr_list):
            vectors = np.column_stack([mode.fields[:, position] for mode in result]) * ratio
            np.testing.assert_allclose(vectors.T @ (first.basis.mass @ vectors), np.eye(2), atol=1e-11)
        coupling = first.normalized_coupling.get_values(second)
        np.testing.assert_allclose(coupling, -second.normalized_coupling.get_values(first), atol=1e-11)
        np.testing.assert_allclose(abs(coupling), abs(modes[0].normalized_coupling.get_values(modes[1])), atol=1e-10)
        assert np.min(result.tracking_overlaps(modes=list(result))[1][1:]) > 0.99


def test_reduced_sweep(solver):
    """Compare full and reduced spectra and force a failed residual check."""
    full = replace(solver, accelerated=False).solve()
    reduced = replace(solver, reduction=ReducedBasis(tolerance=1e-8)).solve()
    settings = reduced.solve_settings
    assert settings["full_solves"] + settings["reduced_solves"] == solver.n_slices
    assert settings["reduced_solves"] > 0
    assert settings["maximum_residual"] <= 1e-8
    for reference, mode in zip(full, reduced, strict=True):
        np.testing.assert_allclose(mode.index.data, reference.index.data, atol=1e-10, rtol=0)
    strict = replace(solver, reduction=ReducedBasis(tolerance=1e-18)).solve()
    assert strict.solve_settings["rejected_projections"] > 0
    assert strict.solve_settings["full_solves"] == solver.n_slices


def test_convergence_and_plots(solver):
    """Expose the refinement history, geometry edges and retained slices."""
    targets = Convergence(effective_index=1e-2, mode_splitting=1e-2, normalized_coupling=1,
                          consecutive=1, max_refinements=1)
    modes = replace(solver, n_slices=3, auto_convergence=targets).solve()
    history = modes.solve_settings["convergence_history"]
    assert modes.solve_settings["converged"]
    assert history[1]["nodes"] > history[0]["nodes"]
    assert history[1]["changes"].keys() == targets.targets.keys()
    assert modes.grid.plot_interactive(show=False).data[-1].name == "Grid"
    assert len(modes.plot_field_interactive(show=False).frames) == 3
    assert len(modes.plot_tracking_interactive(show=False).data) == 3
    tight = Convergence(effective_index=1e-15, max_refinements=1, consecutive=1)
    fd = replace(solver, n_slices=3, grid=FiniteDifference(resolution=31), auto_convergence=tight).solve()
    assert not fd.solve_settings["converged"]
    assert fd.grid.plot_interactive(show_grid=False, show=False).data[0].type == "heatmap"


def test_degenerate_basis_alignment():
    """Undo an arbitrary rotation only within an unresolved eigenvalue block."""
    previous = _Sample(1, np.eye(2), np.array([-3., -3.]), np.eye(2))
    rotation = np.array([[0.8, -0.6], [0.6, 0.8]])
    candidates = replace(previous, ratio=0.98, fields=rotation)
    aligned = _match(previous=previous, candidates=candidates)
    np.testing.assert_allclose(aligned.sample.fields, np.eye(2), atol=1e-14)
    resolved = _match(previous=previous, candidates=replace(candidates, eigenvalues=np.array([-3., -2.99])))
    np.testing.assert_allclose(resolved.sample.fields, rotation)
