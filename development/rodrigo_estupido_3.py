"""Compare adiabaticity for a lantern with three different core radii."""

from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, CrossSection, ModeSolver, Taper, ureg
from SuPyMode.cross_section import GenericFiber

cross_section = CrossSection()
cross_section.add_fused_cladding(
    number_of_fibers=3, fiber_radius=62.5 * ureg.micrometer,
    fusion_degree=0.3, refractive_index=1.4444,
)
cross_section.add_capillary(radius=150 * ureg.micrometer, refractive_index=1.4294)
for position, diameter in zip(cross_section.cladding.cores, (9, 11, 13), strict=True):
    fiber = GenericFiber(position=position)
    fiber.create_and_add_new_structure(
        name="cladding", radius=(62.5 * ureg.micrometer).m_as("meter"), refractive_index=1.4444,
    )
    fiber.create_and_add_new_structure(
        name="core", radius=(diameter / 2 * ureg.micrometer).m_as("meter"), NA=0.14,
    )
    cross_section.fibers.append(fiber)

solver = ModeSolver(
    cross_section=cross_section, wavelength=1550 * ureg.nanometer,
    grid=FiniteDifference(resolution=140), boundaries=[Boundaries()], n_modes=4, n_extra_candidates=3,
)
modes = solver.solve()
taper = Taper(initial_radius=62.5 * ureg.micrometer, add_end_of_taper_section=True)
taper.add_taper_segment(
    alpha=0, initial_heating_length=2 * ureg.millimeter,
    stretching_length=4 * ureg.millimeter,
)
taper.initialize()
modes.plot_adiabatic(add_profile=[taper])
