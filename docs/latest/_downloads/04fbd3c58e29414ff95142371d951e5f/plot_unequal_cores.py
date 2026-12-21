"""
Two cores with unequal radii
============================

Set the radii and indices independently. Inspect both cores in the full cross-section before comparing their fields.
"""

# %%
from importlib.util import find_spec
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode.cross_section import GenericFiber
from SuPyMode.grid import FiniteDifference, FiniteElement

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=2,
    fusion_degree=0.9, fiber_radius=62.5 * ureg.micrometer,
)
cladding.refractive_index = 1.4444

fibers = []
for center, radius, index in zip(cladding.cores, (4.2, 6.2), (1.448, 1.446), strict=True):
    fiber = GenericFiber(position=center)
    fiber.create_and_add_new_structure(name="core", radius=radius * ureg.micrometer, refractive_index=index)
    fibers.append(fiber)
section = CrossSection(cladding=cladding, fibers=fibers)

# %%
# Refine near sampled index changes. Without OptiFEM the example uses
# a Cartesian finite-difference grid at the same sampling resolution.
grid = FiniteElement(resolution=80, refinement_levels=2) if find_spec("OptiFEM") else FiniteDifference(resolution=80)
solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=[Boundaries()],
    grid=grid, n_modes=2, n_extra_candidates=3,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Compare the number of triangles spanning the smaller and larger cores.
modes = solver.solve()
modes.plot_geometry(show_grid=True)

# %%
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])

# %%
# The modes share the same boundary conditions. Inspect the coupling
# as their separation and physical radii decrease together.
modes.plot_normalized_coupling()

# %%
# Compare the coupling to the propagation-constant gap.
modes.plot_adiabatic()
