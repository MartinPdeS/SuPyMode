"""
Three fibers inside a capillary
===============================

Surround three double-clad fibers with a lower-index capillary. Check its outer boundary in the sampled geometry.
"""

# %%
from importlib.util import find_spec
from PyOptik import material
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode.grid import FiniteDifference, FiniteElement

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=3,
    fusion_degree=0.3, fiber_radius=62.5 * ureg.micrometer,
)
cladding.refractive_index = material("SiO2").compute_refractive_index(wavelength)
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
grid = FiniteElement(resolution=80, refinement_levels=2) if find_spec("OptiFEM") else FiniteDifference(resolution=80)
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=[Boundaries()],
    grid=grid, n_modes=4, n_extra_candidates=6,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Compare the triangles along the outer capillary with those near each core.
modes = solver.solve()
modes.plot_geometry(show_grid=True)

# %%
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])
