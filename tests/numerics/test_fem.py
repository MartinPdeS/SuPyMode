"""Public scalar FEM checks against a uniform box and a two-core taper."""

from dataclasses import replace
import matplotlib.pyplot as plt
import numpy
import pytest
from SuPyMode.grid import FiniteDifference, FiniteElement
from SuPyMode import ModeSet, Boundaries, BoundaryValue, CrossSection, ModeSolver, ureg
from SuPyMode.cross_section import GenericFiber

fem = pytest.importorskip("OptiFEM")
pytest.importorskip("scipy")


@pytest.fixture
def configuration():
    """Build a full-domain two-core taper in silica."""
    fibers = []
    for center in (-7e-6, 7e-6):
        fiber = GenericFiber(position=(center, 0.0))
        fiber.create_and_add_new_structure(name="core", radius=4.5e-6, refractive_index=1.453)
        fibers.append(fiber)
    bounds = ureg.Quantity([-32, 32], "micrometer")
    return ModeSolver(
        cross_section=CrossSection(fibers=fibers, background_index=1.444, x_bounds=bounds, y_bounds=bounds),
        wavelength=1550 * ureg.nanometer,
        boundaries=[Boundaries()],
        grid=FiniteElement(resolution=41),
        n_modes=2,
        n_extra_candidates=2,
        auto_label=False,
        slice_algorithm="linear",
        n_slices=3,
        inverse_taper_ratio_end=0.8,
    )


@pytest.mark.parametrize("order", [1, 2])
def test_box_convergence(configuration, order):
    """Check the fundamental Dirichlet eigenpair at every transverse scale."""
    configuration.cross_section.background_index = 1.453
    errors = []
    for resolution in (13, 25):
        modes = replace(configuration, grid=FiniteElement(resolution=resolution, element_order=order), n_modes=1).solve()
        parameters = modes.model_parameters
        width = numpy.ptp(parameters.x_vector) * parameters.itr_list
        height = numpy.ptp(parameters.y_vector) * parameters.itr_list
        exact = numpy.sqrt(1.453**2 - (1550e-9 / 2)**2 * (width**-2 + height**-2))
        errors.append(numpy.max(abs(modes[0].index.data - exact)))
        assert modes.solve_settings["eigensolver_calls"] == 3
    assert errors[1] < errors[0] / 3
    assert errors[1] < (1e-6 if order == 1 else 1e-8)


def test_adaptive_field_export(configuration):
    """Compare adaptive endpoints with linear sampling on an even grid."""
    solver = replace(configuration, grid=FiniteElement(resolution=42))
    linear = solver.solve()
    adaptive = replace(solver, slice_algorithm="adaptive").solve()
    assert not adaptive.weak_mode_matches
    assert adaptive.solve_settings["eigensolver_calls"] >= 5
    for mode, reference in zip(adaptive, linear, strict=True):
        numpy.testing.assert_allclose(mode.index.data[[0, -1]], reference.index.data[[0, -1]], atol=1e-10, rtol=0)
        field = mode.field.get_field(slice_number=0)
        assert numpy.isfinite(field).all()
        assert numpy.max(abs(field)) > 0
    assert numpy.isfinite(adaptive[0].normalized_coupling.get_values(adaptive[1])).all()


def test_fem_settings(configuration):
    """Reject unsupported symmetry reductions and invalid discretizations."""
    with pytest.raises(ValueError, match="zero boundaries"):
        replace(configuration, boundaries=[Boundaries(left=BoundaryValue.SYMMETRIC)])
    with pytest.raises(ValueError, match="element_order"):
        FiniteElement(resolution=41, element_order=3)
    with pytest.raises(TypeError, match="grid"):
        replace(configuration, grid="invalid")


def test_two_core_modes(configuration):
    """Check index splitting and even/odd parity across a short taper."""
    solver = replace(configuration, grid=FiniteElement(resolution=81), inverse_taper_ratio_end=0.97)
    modes = solver.solve()
    baseline = replace(solver, grid=FiniteDifference(resolution=81)).solve()
    assert not modes.weak_mode_matches and not baseline.weak_mode_matches
    for mode, reference in zip(modes, baseline, strict=True):
        numpy.testing.assert_allclose(mode.index.data, reference.index.data, atol=3e-4, rtol=0)
        field = mode.field.get_field(slice_number=0)
        other = reference.field.get_field(slice_number=0)
        overlap = abs(numpy.vdot(field, other)) / numpy.linalg.norm(field) / numpy.linalg.norm(other)
        assert overlap > 0.99
    gap = modes[0].index.data - modes[1].index.data
    numpy.testing.assert_allclose(gap, baseline[0].index.data - baseline[1].index.data, rtol=0.15, atol=0)


@pytest.mark.parametrize("order", [1, 2])
def test_fem_grid(configuration, order, tmp_path):
    """Compare geometry edges with OptiFEM on even grids before and after reload."""
    modes = replace(configuration, grid=FiniteElement(resolution=18, element_order=order)).solve()
    plain = modes.plot_field(slice_list=[0], show=False)
    assert all(len(axis.collections) == 1 for axis in plain.axes)
    plt.close(plain)
    restored = ModeSet.load(filename=modes.save(filename=tmp_path / "grid.npz"))
    count = 17 if order == 1 else 9
    space = fem.rectangle_mesh(size=(64, 64), shape=(count, count))
    if order == 2:
        space = space.quadratic()
    vertices = space.cells[:, :3]
    pairs = numpy.stack((vertices, numpy.roll(vertices, -1, axis=1)), axis=-1).reshape(-1, 2)
    edges = space.points[numpy.unique(numpy.sort(pairs, axis=1), axis=0)] - 32
    expected = {tuple(sorted(map(tuple, edge.round(8)))) for edge in edges}
    for basis in (modes, restored):
        figure = basis.plot_geometry(show_grid=True, slice_number=-1, show=False)
        try:
            mesh, grid = figure.axes[0].collections
            numpy.testing.assert_allclose(mesh.get_coordinates()[0, :2, 0].mean() * 1e6, -32 * 0.8)
            plotted = numpy.asarray(grid.get_segments()) * 1e6 / 0.8
            actual = {tuple(sorted(map(tuple, edge.round(8)))) for edge in plotted}
            assert actual == expected
        finally:
            plt.close(figure)


def test_local_refinement_accuracy(configuration, tmp_path):
    """Concentrate triangles near cores and retain the two-mode splitting."""
    fine = replace(configuration, grid=FiniteElement(resolution=81), inverse_taper_ratio_end=0.55)
    uniform = fine.solve()
    local = replace(fine, grid=replace(fine.grid, refinement_levels=2)).solve()
    assert local.solve_settings["interior_nodes"] < uniform.solve_settings["interior_nodes"] / 2
    assert not local.weak_mode_matches
    # Bound changes to the much smaller splitting separately from the indices.
    for mode, reference in zip(local, uniform, strict=True):
        numpy.testing.assert_allclose(mode.index.data, reference.index.data, atol=3e-5, rtol=0)
        assert numpy.isfinite(mode.field.data).all()
    numpy.testing.assert_allclose(local[0].index.data - local[1].index.data,
                                  uniform[0].index.data - uniform[1].index.data, rtol=0.03, atol=0)
    segments = local.grid.segments()
    midpoint = segments.mean(axis=1) * 1e6
    lengths = numpy.linalg.norm(segments[:, 0] - segments[:, 1], axis=1)
    radius = numpy.hypot(abs(midpoint[:, 0]) - 7, midpoint[:, 1])
    assert numpy.median(lengths[abs(radius - 4.5) < 1]) < numpy.median(lengths[radius > 20]) / 2
    restored = ModeSet.load(filename=local.save(filename=tmp_path / "local.npz"))
    numpy.testing.assert_allclose(restored.grid.segments(scale=restored.model_parameters.itr_list[-1]), segments * 0.55)


def test_refinement_limits(configuration):
    """Reject invalid settings and leave homogeneous media uniformly meshed."""
    for invalid in (-1, 0.5, True):
        with pytest.raises(ValueError, match="refinement_levels"):
            replace(configuration.grid, refinement_levels=invalid)
    with pytest.raises(TypeError):
        FiniteDifference(resolution=41, refinement_levels=1)
    with pytest.raises(ValueError, match="refinement_levels"):
        replace(configuration, grid=replace(configuration.grid, refinement_levels=20)).solve()
    configuration.cross_section.background_index = 1.453
    uniform = configuration.solve()
    refined = replace(configuration, grid=replace(configuration.grid, refinement_levels=1)).solve()
    assert refined.solve_settings["triangle_count"] == uniform.solve_settings["triangle_count"]
    numpy.testing.assert_allclose(refined[0].index.data, uniform[0].index.data)


@pytest.mark.parametrize("order", [1, 2])
def test_local_refinement_offset_domain(configuration, order):
    """Preserve asymmetric physical bounds through refinement and taper scaling."""
    configuration.cross_section.x_bounds = ureg.Quantity([-30, 34], "micrometer")
    solver = replace(configuration, grid=FiniteElement(element_order=order, resolution=42, refinement_levels=1), slice_algorithm="adaptive")
    modes = solver.solve()
    points = modes.grid.segments(scale=modes.model_parameters.itr_list[-1]).reshape(-1, 2) * 1e6
    numpy.testing.assert_allclose(points.min(axis=0), [-24, -25.6])
    numpy.testing.assert_allclose(points.max(axis=0), [27.2, 25.6])
    assert numpy.isfinite(modes[0].field.data).all()


@pytest.mark.parametrize("order", [1, 2])
def test_gradient_jump_integral(order):
    """Integrate a known kink across the unit diagonal and reject smooth fields."""
    from SuPyMode._fem import GradientJumps

    linear = fem.rectangle_mesh(size=(1, 1), shape=(1, 1))
    space = linear.quadratic() if order == 2 else linear
    x, y = space.points.T
    smooth = (2 * x - y)**order
    kink = numpy.maximum(x - y, 0) * x**(order - 1)
    fields = numpy.column_stack((smooth, kink))
    scores = GradientJumps(linear=linear).squared(values=fields[space.cells])
    numpy.testing.assert_allclose(scores[:, 0], 0, atol=1e-26)
    # Each side receives half the integral of (2 t**(order-1))**2 for 0 <= t <= 1.
    numpy.testing.assert_allclose(scores[:, 1], 2 / (2 * order - 1), rtol=1e-13)


@pytest.mark.parametrize("order", [1, 2])
def test_field_refinement_box(configuration, order):
    """Improve a homogeneous Dirichlet box mode without any material interface."""
    configuration.cross_section.background_index = 1.453
    solver = replace(configuration, grid=FiniteElement(resolution=13, element_order=order), n_modes=1)
    baseline = solver.solve()
    refined = replace(solver, grid=replace(solver.grid, field_refinement_steps=2)).solve()
    parameters = refined.model_parameters
    width = numpy.ptp(parameters.x_vector) * parameters.itr_list
    height = numpy.ptp(parameters.y_vector) * parameters.itr_list
    exact = numpy.sqrt(1.453**2 - (1550e-9 / 2)**2 * (width**-2 + height**-2))
    assert numpy.max(abs(refined[0].index.data - exact)) < numpy.max(abs(baseline[0].index.data - exact))
    assert refined.solve_settings["triangle_count"] > baseline.solve_settings["triangle_count"]
    assert refined.solve_settings["field_refinement_calls"] == 6
    assert refined.solve_settings["eigensolver_calls"] == 9


def test_field_refinement_stopping_and_archive(configuration, tmp_path):
    """Preserve the common refined grid and its diagnostics across an archive."""
    solver = replace(configuration, grid=FiniteElement(resolution=81, refinement_levels=2, field_refinement_steps=3, field_refinement_tolerance=0.08), inverse_taper_ratio_end=0.55)
    modes = solver.solve()
    first, last = modes.solve_settings["field_refinement_history"]
    assert first["marked"] > 0 and last["marked"] == 0
    assert first["relative_jump"] > 0.08 >= last["relative_jump"]
    assert last["triangles"] == modes.solve_settings["triangle_count"]
    assert not modes.weak_mode_matches
    restored = ModeSet.load(filename=modes.save(filename=tmp_path / "pilot.npz"))
    assert restored.solve_settings == modes.solve_settings
    numpy.testing.assert_allclose(restored.grid.segments(scale=restored.model_parameters.itr_list[-1]), modes.grid.segments() * 0.55)
    assert numpy.isfinite(restored[1].field.data).all()


def test_field_refinement_controls(configuration):
    """Reject invalid budgets and unsupported backends before assembling a mesh."""
    for invalid in (-1, True, 0.5):
        with pytest.raises(ValueError, match="field_refinement_steps"):
            replace(configuration.grid, field_refinement_steps=invalid)
    for invalid in (0, 1.1, numpy.nan, True):
        with pytest.raises(ValueError, match="field_refinement_fraction"):
            replace(configuration.grid, field_refinement_fraction=invalid)
    for invalid in (-1, numpy.inf):
        with pytest.raises(ValueError, match="field_refinement_tolerance"):
            replace(configuration.grid, field_refinement_tolerance=invalid)
    with pytest.raises(TypeError):
        FiniteDifference(resolution=41, field_refinement_steps=1)

def test_initial_and_solved_mesh(configuration, monkeypatch, tmp_path):
    """Preview interface refinement with no pilot solves and retain final connectivity."""
    from SuPyMode._fem import FiniteElementSolver
    solver = replace(configuration, grid=FiniteElement(resolution=41, refinement_levels=1, field_refinement_steps=1))
    with monkeypatch.context() as context:
        context.setattr(FiniteElementSolver, "_probe_slice", None)
        initial = solver.build_grid()
    figure = initial.plot(show=False)
    assert len(figure.axes[0].collections) == 2
    plt.close(figure)
    modes = solver.solve()
    assert modes.grid.n_elements == modes.solve_settings["triangle_count"] > initial.n_elements
    assert modes.grid.n_nodes > initial.n_nodes
    assert modes.grid.cells.shape == (modes.grid.n_elements, 6)
    assert modes.grid.points.shape == (modes.grid.n_nodes, 2)
    restored = ModeSet.load(filename=modes.save(filename=tmp_path / "mesh.npz"))
    numpy.testing.assert_array_equal(restored.grid.cells, modes.grid.cells)
    numpy.testing.assert_array_equal(restored.grid.points, modes.grid.points)
    numpy.testing.assert_array_equal(restored.grid.refractive_index, modes.grid.refractive_index)
