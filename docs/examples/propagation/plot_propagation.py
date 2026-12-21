"""
Launch one mode into a three-fiber capillary
============================================

Propagate a unit launch in a three-mode basis and follow the fraction of power in each mode.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
from importlib.util import find_spec
import matplotlib.pyplot as plt
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, Taper, TransverseStructure, ureg
from SuPyMode.grid import FiniteDifference, FiniteElement

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=3,
    fusion_degree=0.3, fiber_radius=62.5 * ureg.micrometer,
)
cladding.refractive_index = 1.4444
capillary = TransverseStructure()
capillary.add_center_fiber(fiber_radius=150 * ureg.micrometer)
capillary.refractive_index = cladding.refractive_index - 0.015
section = CrossSection(cladding=cladding, capillary=capillary)
profiles = ("DCF1300S_20", "DCF1300S_26", "DCF1300S_33")
for core, name in enumerate(profiles):
    section.add_fiber(name=name, core=core, clad_refractive_index=cladding.refractive_index)

# %%
# Refine near sampled index changes. Without OptiFEM the example uses
# a Cartesian finite-difference grid at the same sampling resolution.
grid = FiniteElement(resolution=61, refinement_levels=2) if find_spec("OptiFEM") else FiniteDifference(resolution=61)
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=[Boundaries()],
    grid=grid, n_modes=3, n_extra_candidates=6,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Inspect the transverse mesh before following the power along the taper.
modes = solver.solve()
modes.plot_geometry(show_grid=True)

# %%
profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)
profile.add_taper_segment(alpha=0, initial_heating_length=100 * ureg.micrometer, stretching_length=5 * ureg.micrometer)
profile.initialize()

# %%
result = modes.propagate(taper=profile, launch=modes[0])
print("Largest power drift", abs(result.total_power - 1).max())
result.plot_power()
plt.show()
