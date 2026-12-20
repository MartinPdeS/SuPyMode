"""
Launch one mode into a three-fiber capillary
============================================

Propagate a unit launch in a three-mode basis and follow the fraction of power in each mode.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
import matplotlib.pyplot as plt
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, Taper, TransverseStructure, ureg
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=3,
    fusion_degree=0.3, fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)
cladding.refractive_index = 1.4444
capillary = TransverseStructure()
capillary.add_center_fiber(fiber_radius=(150 * ureg.micrometer).m_as("meter"))
capillary.refractive_index = cladding.refractive_index - 0.015
section = CrossSection(cladding=cladding, capillary=capillary)
profiles = ("DCF1300S_20", "DCF1300S_26", "DCF1300S_33")
for core, name in enumerate(profiles):
    section.add_fiber(name=name, core=core, clad_refractive_index=cladding.refractive_index)

solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=[Boundaries()],
    grid=FiniteDifference(resolution=61), n_modes=3, n_extra_candidates=6,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Inspect the sampled index on the solved domain.
solver.build_grid().plot(show_grid=False)

# %%
modes = solver.solve()
profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)
profile.add_taper_segment(alpha=0, initial_heating_length=100 * ureg.micrometer, stretching_length=5 * ureg.micrometer)
profile.initialize()

# %%
result = modes.propagate(taper=profile, launch=modes[0])
print("Largest power drift", abs(result.total_power - 1).max())
result.plot_power()
plt.show()
