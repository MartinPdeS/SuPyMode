"""Inspect the mesh and effective indices of a three-fiber lantern."""

from SuPyMode.grid import FiniteDifference
from SuPyMode import Boundaries, CrossSection, ModeSolver, ureg

cross_section = CrossSection()
cross_section.add_fused_cladding(
    number_of_fibers=3, fiber_radius=62.5 * ureg.micrometer,
    fusion_degree=0.3, refractive_index=1.4444,
)
cross_section.add_capillary(radius=150 * ureg.micrometer, refractive_index=1.4294)
for core, name in enumerate(("DCF1300S_20", "DCF1300S_26", "DCF1300S_33")):
    cross_section.add_fiber(name=name, clad_refractive_index=1.4444, core=core)

solver = ModeSolver(
    cross_section=cross_section, wavelength=1550 * ureg.nanometer,
    grid=FiniteDifference(resolution=100), boundaries=[Boundaries()], n_modes=6, n_extra_candidates=6,
    inverse_taper_ratio_end=0.1,
)
modes = solver.solve()
modes.plot_geometry()
modes.plot_index()
