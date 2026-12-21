"""
Combine a custom core with two catalog fibers
=============================================

Place a layered core beside two double-clad fibers. Inspect the full domain because the three profiles differ.
"""

# %%
from PyOptik import material
from SuPyMode import Boundaries, CrossSection, ModeSolver, StructureType, TransverseStructure, ureg
from SuPyMode.cross_section import GenericFiber
from SuPyMode.grid import FiniteDifference

wavelength = 1550 * ureg.nanometer
cladding = TransverseStructure()
cladding.add_structure(
    structure_type=StructureType.CIRCULAR, number_of_fibers=3,
    fusion_degree=0.3, fiber_radius=62.5 * ureg.micrometer,
)
cladding.refractive_index = material("SiO2").compute_refractive_index(wavelength)

custom = GenericFiber(position=cladding.cores[0])
custom.create_and_add_new_structure(name="outer-clad", radius=62.5 * ureg.micrometer, refractive_index=cladding.refractive_index)
custom.create_and_add_new_structure(name="inner-clad", radius=20 * ureg.micrometer, NA=0.13)
custom.create_and_add_new_structure(name="core", radius=4.6 * ureg.micrometer, NA=0.13)
section = CrossSection(cladding=cladding, fibers=[custom])
profiles = ("DCF1300S_42", "DCF1300S_33")
for core, name in enumerate(profiles, start=1):
    section.add_fiber(name=name, core=core, clad_refractive_index=cladding.refractive_index)

solver = ModeSolver(
    cross_section=section, wavelength=wavelength, boundaries=[Boundaries()],
    grid=FiniteDifference(resolution=61), n_modes=2, n_extra_candidates=5,
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, auto_label=False,
)

# %%
# Inspect the sampled index on the solved domain.
solver.build_grid().plot(show_grid=False)

# %%
modes = solver.solve()
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])
