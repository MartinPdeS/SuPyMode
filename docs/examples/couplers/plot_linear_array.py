"""
A linear array of four dissimilar fibers
========================================

Place four double-clad fibers in a row. Reflection across the horizontal axis lets us solve the upper half.
"""

# %%
from PyOptik import material
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode import BoundaryValue, DomainAlignment
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.LINEAR, number_of_fibers=4,
    fusion_degree=0.3, fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)
cladding.refractive_index = material("SiO2").compute_refractive_index(wavelength.m_as("meter"))
section = CrossSection(cladding=cladding, y_bounds=DomainAlignment.TOP)
profiles = ("DCF1300S_42", "DCF1300S_33", "DCF1300S_26", "DCF1300S_20")
for core, name in enumerate(profiles):
    section.add_fiber(name=name, core=core, clad_refractive_index=cladding.refractive_index)

boundaries = [
    Boundaries(bottom=BoundaryValue.SYMMETRIC),
    Boundaries(bottom=BoundaryValue.ANTI_SYMMETRIC),
]

solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=boundaries,
    grid=FiniteDifference(resolution=80), n_modes=2, n_extra_candidates=6,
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
# Compare the tracked propagation constants through their effective indices.
modes.plot_index()
