"""
Four identical fibers with mirror symmetry
==========================================

Solve a quadrant of a circular four-fiber bundle. Identical cores preserve both reflection planes.
"""

# %%
from PyOptik import material
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode import BoundaryValue, DomainAlignment
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=4,
    fusion_degree=0.5, fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)
cladding.refractive_index = material("SiO2").compute_refractive_index(wavelength.m_as("meter"))
section = CrossSection(cladding=cladding, x_bounds=DomainAlignment.LEFT, y_bounds=DomainAlignment.BOTTOM)
for core in range(4):
    section.add_fiber(name="DCF1300S_33", core=core, clad_refractive_index=cladding.refractive_index)

boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.ANTI_SYMMETRIC),
]

solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=boundaries,
    grid=FiniteDifference(resolution=60), n_modes=2, n_extra_candidates=2,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Inspect the sampled index on the solved domain.
solver.build_grid().plot(show_grid=False)

# %%
modes = solver.solve()
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])

# %%
# Compare propagation constants in the two reflection sectors.
modes.plot_beta()
