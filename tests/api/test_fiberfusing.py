"""Exercise FiberFusing bundles through the native mode solver."""

from dataclasses import replace
import numpy
import pytest
from FiberFusing import Fiber, FiberBundle, Material
from matplotlib.figure import Figure
from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, ModeSolver, ureg


def test_bundle_mesh_reaches_native_solver():
    """Preserve the conservative index map through a two-core solve."""
    bundle = FiberBundle.linear(fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4, scale=0.15, pitch_scale=0.15, core_scale=0.15)
    solver = ModeSolver(
        cross_section=bundle,
        wavelength=1550 * ureg.nanometer,
        grid=FiniteDifference(resolution=41),
        boundaries=[Boundaries()],
        n_modes=2,
        n_slices=3,
        slice_algorithm="linear",
        inverse_taper_ratio_end=0.97,
        auto_label=False,
    )
    expected = bundle.rasterize(wavelength=1.55e-6, resolution=41, method="conservative")
    preview = solver.build_grid()
    assert isinstance(preview.plot(show=False), Figure)
    modes = solver.solve()
    numpy.testing.assert_allclose(modes.model_parameters.mesh, expected.refractive_index, rtol=1e-13)
    taper = bundle.taper(length=50 * ureg.micrometer, waist_ratio=0.97)
    output = modes.propagate(taper=taper, launch=modes[0])
    numpy.testing.assert_allclose(output.total_power, 1, atol=1e-6)
    with pytest.raises(ValueError, match="FiberBundle"):
        modes.propagate(taper=replace(taper, bundle=replace(bundle, fusion_degree=0.1)), launch=modes[0])
    for mode in modes:
        assert numpy.isfinite(mode.beta.data).all()


def test_bundle_tracks_solver_wavelength_and_resolution():
    """Reevaluate dispersive silica when reusing the same bundle."""
    fiber = Fiber.from_catalog(name="SMF28", cladding=Material.fused_silica)
    bundle = FiberBundle.circular(fiber=fiber, count=1)
    solver = ModeSolver(cross_section=bundle, wavelength=1550 * ureg.nanometer, grid=FiniteDifference(resolution=41), boundaries=[Boundaries()])
    updated = replace(solver, wavelength=1.31 * ureg.micrometer, grid=FiniteDifference(resolution=51))
    for configuration, wavelength in ((solver, 1.55e-6), (updated, 1.31e-6)):
        section = configuration.build_grid()
        assert section.refractive_index.shape == (configuration.grid.resolution, configuration.grid.resolution)
        numpy.testing.assert_allclose(section.refractive_index[configuration.grid.resolution // 2, configuration.grid.resolution // 4], Material.fused_silica(wavelength), rtol=1e-13)
