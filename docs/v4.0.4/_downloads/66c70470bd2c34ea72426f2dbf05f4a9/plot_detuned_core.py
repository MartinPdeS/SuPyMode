"""
Change one core in a four-fiber ring
====================================

Replace one of four identical DCF1300S_33 fibers with DCF1300S_26. Solve the full ring to retain the different core.
"""

# %%
from importlib.util import find_spec
from PyOptik import material
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode.grid import FiniteDifference, FiniteElement

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=4,
    fusion_degree=0.3, fiber_radius=62.5 * ureg.micrometer,
)
cladding.refractive_index = material("SiO2").compute_refractive_index(wavelength)
section = CrossSection(cladding=cladding)
profiles = ("DCF1300S_33", "DCF1300S_33", "DCF1300S_26", "DCF1300S_33")
for core, name in enumerate(profiles):
    section.add_fiber(name=name, core=core, clad_refractive_index=cladding.refractive_index)

# %%
# Refine near sampled index changes. Without OptiFEM the example uses
# a Cartesian finite-difference grid at the same sampling resolution.
grid = FiniteElement(resolution=60, refinement_levels=2) if find_spec("OptiFEM") else FiniteDifference(resolution=60)
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=[Boundaries()],
    grid=grid, n_modes=4, n_extra_candidates=3,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Check the mesh around all four cores, including the detuned one.
modes = solver.solve()
modes.plot_geometry(show_grid=True)

# %%
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])

# %%
# Compare the tracked propagation constants through their effective indices.
modes.plot_index()
