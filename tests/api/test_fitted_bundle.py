"""Continuous bundle boundaries in the scalar FEM solver."""
from dataclasses import replace
import matplotlib.pyplot as plt
import numpy
import pytest
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSet, ModeSolver, ureg
from SuPyMode.grid import FiniteElement

pytest.importorskip("OptiFEM")


def test_subpixel_core_and_bore(monkeypatch, tmp_path):
    """Preserve core area and bore material through refinement and archiving."""
    fiber = Fiber.from_catalog(name="SMF28")
    bundle = FiberBundle.circular(fiber=fiber, count=1, core_scale=0.5, bores=((22e-6, 0, 7e-6),))
    solver = ModeSolver(
        cross_section=bundle,
        wavelength=1550 * ureg.nanometer,
        grid=FiniteElement(resolution=20, padding=4 * ureg.micrometer, refinement_levels=1, field_refinement_steps=1),
        boundaries=[Boundaries()],
        n_modes=1,
        n_extra_candidates=2,
        n_slices=2,
        slice_algorithm="linear",
        inverse_taper_ratio_end=0.97,
        auto_label=False,
    )

    def reject_rasterization(*args, **kwargs):
        """Detect any dependency on the rasterizer, even during preview."""
        pytest.fail("FEM must use the material regions directly.")

    monkeypatch.setattr(FiberBundle, "rasterize", reject_rasterization)
    preview = solver.build_grid()
    modes = solver.solve()
    restored = ModeSet.load(filename=modes.save(filename=tmp_path / "bundle.npz"))
    assert modes.grid.n_elements > preview.n_elements
    numpy.testing.assert_array_equal(modes.grid.element_index, restored.grid.element_index)
    core = bundle.material_regions(wavelength=solver.wavelength)[-1]
    left, bottom, right, top = bundle.geometry[0].bounds
    width = max(right - left, top - bottom) + 8e-6
    for mesh in (preview, modes.grid, restored.grid):
        assert mesh.refractive_index.max() < core.index
        vertices = mesh.points[mesh.cells[:, :3]]
        areas = numpy.linalg.det(vertices[:, 1:] - vertices[:, :1]) / 2
        numpy.testing.assert_allclose(areas.sum(), width**2, rtol=1e-10)
        # A regular inscribed 32-gon underestimates a circle by about 0.64%.
        numpy.testing.assert_allclose(areas[mesh.element_index == core.index].sum(), numpy.pi * core.ellipse[2]**2, rtol=0.007)
        in_bore = numpy.linalg.norm(vertices.mean(axis=1) - [22e-6, 0], axis=1) < 6e-6
        assert in_bore.any() and numpy.all(mesh.element_index[in_bore] == 1)
    figure = restored.grid.plot(show=False)
    numpy.testing.assert_array_equal(figure.axes[0].collections[0].get_array(), restored.grid.element_index)
    plt.close(figure)
    with pytest.raises(ValueError, match="Diffused"):
        replace(solver, cross_section=replace(bundle, diffusion=1e-6)).build_grid()


def test_fused_bundle_convergence():
    """Compare progressively fitted glass areas with the nonconvex source polygon."""
    bundle = FiberBundle.linear(fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
                                scale=0.15, pitch_scale=0.15, core_scale=0.15)
    errors = []
    for resolution in (21, 41, 81):
        solver = ModeSolver(cross_section=bundle, wavelength=1.55 * ureg.micrometer, boundaries=[Boundaries()],
                            grid=FiniteElement(resolution=resolution, refinement_levels=1))
        mesh = solver.build_grid()
        glass = mesh.points[mesh.cells[mesh.element_index > 1, :3]]
        area = numpy.linalg.det(glass[:, 1:] - glass[:, :1]).sum() / 2
        errors.append(abs(area / bundle.geometry[0].area - 1))
    assert errors[2] < errors[1] < errors[0]
    assert errors[2] < 0.001


@pytest.mark.parametrize("order", [1, 2])
def test_fitted_interface_edges(order):
    """Check that adjacent core and cladding elements share a closed elliptical boundary."""
    fiber = Fiber.step_index(core_radius=4e-6, cladding_radius=40e-6, cladding=1.44, numerical_aperture=0.1)
    bundle = FiberBundle.circular(fiber=fiber, count=1, ellipticity=2.25)
    solver = ModeSolver(
        cross_section=bundle,
        wavelength=1550 * ureg.nanometer,
        boundaries=[Boundaries()],
        grid=FiniteElement(resolution=41, element_order=order, padding=5 * ureg.micrometer),
    )
    mesh = solver.build_grid()
    assert mesh.cells.shape[1] == (3 if order == 1 else 6)
    core = numpy.isclose(mesh.element_index, numpy.hypot(1.44, 0.1))
    cladding = numpy.isclose(mesh.element_index, 1.44)
    edges = mesh.cells[:, [[0, 1], [1, 2], [2, 0]]]
    material_edges = []
    for mask in (core, cladding):
        pairs = numpy.sort(edges[mask].reshape(-1, 2), axis=1)
        unique, counts = numpy.unique(pairs, axis=0, return_counts=True)
        material_edges.append({tuple(pair) for pair in unique[counts == 1]})
    core_boundary, cladding_boundary = material_edges
    assert core_boundary and core_boundary.issubset(cladding_boundary)
    nodes, degree = numpy.unique(list(core_boundary), return_counts=True)
    assert numpy.all(degree == 2)
    # Ellipticity preserves area and multiplies the vertical radius by 1.5.
    x, y = mesh.points[nodes].T
    radial_distance = numpy.hypot(x / (4e-6 / 1.5), y / 6e-6)
    numpy.testing.assert_allclose(radial_distance, 1, atol=0.01)


def test_field_pass_preserves_output_axes():
    """Refine the two-core gallery mesh without changing its Cartesian sampling."""
    bundle = FiberBundle.linear(fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
                                scale=0.15, pitch_scale=0.15, core_scale=0.15)
    solver = ModeSolver(
        cross_section=bundle,
        wavelength=1550 * ureg.nanometer,
        boundaries=[Boundaries()],
        grid=FiniteElement(resolution=81, refinement_levels=1, field_refinement_steps=1),
        n_modes=2, n_extra_candidates=2, n_slices=3, auto_label=False,
        slice_algorithm="linear", inverse_taper_ratio_end=0.97,
    )
    initial = solver.build_grid()
    modes = solver.solve()
    assert modes.grid.n_elements > initial.n_elements
    assert modes.grid.refractive_index.shape == (81, 81)
    numpy.testing.assert_array_equal(initial.x, modes.grid.x)
    numpy.testing.assert_array_equal(initial.y, modes.grid.y)
    numpy.testing.assert_array_equal(initial.refractive_index, modes.grid.refractive_index)
    assert numpy.isfinite(modes[0].fields).all()
