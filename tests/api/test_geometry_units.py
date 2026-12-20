"""Check the dimensional boundary between SuPyMode and FiberFusing."""

import numpy as np
import pytest
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode.cross_section import GenericFiber
from SuPyMode.grid import FiniteDifference


def test_equivalent_geometry_units_give_identical_samples():
    """Changing display units preserves the physical axes and sampled index."""
    grids = []
    for radius, position in [
        (150 * ureg.micrometer, (7 * ureg.micrometer, -2000 * ureg.nanometer)),
        (0.15 * ureg.millimeter, np.array([7000, -2000]) * ureg.nanometer),
    ]:
        capillary = TransverseStructure()
        capillary.add_center_fiber(fiber_radius=radius)
        capillary.refractive_index = 1.444
        fiber = GenericFiber(position=position)
        fiber.create_and_add_new_structure(name="core", radius=12 * ureg.micrometer, refractive_index=1.453)
        solver = ModeSolver(
            cross_section=CrossSection(capillary=capillary, fibers=[fiber]),
            wavelength=1550 * ureg.nanometer, grid=FiniteDifference(resolution=81), boundaries=[Boundaries()],
        )
        grids.append(solver.build_grid())
    np.testing.assert_allclose(grids[0].x, grids[1].x)
    np.testing.assert_allclose(grids[0].y, grids[1].y)
    np.testing.assert_array_equal(grids[0].refractive_index, grids[1].refractive_index)
    assert grids[0].refractive_index.max() == pytest.approx(1.453)
    assert grids[0].x.max() >= 150e-6


def test_physical_offsets_and_angles():
    """The two cores rotate onto the vertical axis and shift together."""
    profile = TransverseStructure()
    profile.add_structure(
        structure_type=StructureType.LINEAR, number_of_fibers=2, fiber_radius=62.5 * ureg.micrometer,
        angle_shift=np.pi / 2 * ureg.radian, position_shift=(2 * ureg.micrometer, 0 * ureg.meter),
    )
    np.testing.assert_allclose([point.x for point in profile.cores], 2e-6)
    profile.translate(np.array([-2, 0]) * ureg.micrometer)
    profile.rotate(90 * ureg.degree)
    np.testing.assert_allclose([point.y for point in profile.cores], 0, atol=1e-15)
    fiber = GenericFiber(position=profile.cores[0])
    fiber.create_and_add_new_structure(name="core", radius=4 * ureg.micrometer, refractive_index=1.45)
    fiber.set_position((1 * ureg.millimeter, 1 * ureg.micrometer))
    assert fiber.core.position == pytest.approx((1e-3, 1e-6))


@pytest.mark.parametrize("radius", [
    1 * ureg.second, -1 * ureg.meter, np.nan * ureg.meter, np.array([1, 2]) * ureg.meter,
])
def test_invalid_radii(radius):
    """Both geometry builders reject invalid lengths before constructing shapes."""
    with pytest.raises(ValueError):
        TransverseStructure().add_center_fiber(fiber_radius=radius)
    with pytest.raises(ValueError):
        GenericFiber().create_and_add_new_structure(name="core", radius=radius, refractive_index=1.45)


def test_invalid_offsets_and_angles():
    """Reject invalid vector shapes, incompatible dimensions and unitless angles."""
    with pytest.raises(ValueError):
        GenericFiber(position=np.ones(3) * ureg.meter)
    with pytest.raises(ValueError):
        GenericFiber(position=(1 * ureg.meter, 2 * ureg.second))
    with pytest.raises(ValueError):
        TransverseStructure().rotate(2 * ureg.dimensionless)
