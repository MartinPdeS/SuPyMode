"""
Two cores with unequal radii
============================

Set the radii and indices independently. Inspect both cores in the full cross-section before comparing their fields.
"""

# %%
import matplotlib.pyplot as plt
from SuPyMode.grid import FiniteDifference
from SuPyMode import CrossSection, ModeSolver, ureg
from SuPyMode import TransverseStructure, Boundaries, DomainAlignment, StructureType
from SuPyMode.cross_section import GenericFiber

wavelength = 1550 * ureg.nanometer

clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=2,
    fusion_degree=0.9,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = 1.4444

fiber_0 = GenericFiber(position=clad_structure.cores[0])

fiber_0.create_and_add_new_structure(
    name="core", refractive_index=1.4480, radius=(4.2 * ureg.micrometer).m_as("meter")
)

fiber_1 = GenericFiber(position=clad_structure.cores[1])

fiber_1.create_and_add_new_structure(
    name="core", refractive_index=1.4460, radius=(6.2 * ureg.micrometer).m_as("meter")
)

cross_section = CrossSection(
    fibers=[fiber_0, fiber_1], cladding=clad_structure,
    x_bounds=DomainAlignment.CENTERING, y_bounds=DomainAlignment.CENTERING,
)
solver = ModeSolver(
    cross_section=cross_section, wavelength=wavelength, grid=FiniteDifference(resolution=80),
    boundaries=[Boundaries()],
    # A short illustrative sweep. Refine both grids before using coupling values.
    slice_algorithm="adaptive",
    n_slices=5,
    adaptive_max_slices=25,
    inverse_taper_ratio_end=0.97,
    n_modes=2, n_extra_candidates=3,
)

# %%
# Inspect the rasterized index
# ----------------------------
# Check the core locations and the clearance to the outer boundary.
# The array uses (y, x) order. The second panel masks air so the
# smaller index differences within the glass are visible.
mesh = solver.build_grid()
x = mesh.x * 1e6
y = mesh.y * 1e6
glass = mesh.refractive_index > 1.4
figure, axes = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
for axis, title, lower in zip(axes, ("Full index range", "Glass detail"),
                              (mesh.refractive_index.min(), mesh.refractive_index[glass].min()), strict=True):
    colors = plt.get_cmap("viridis").with_extremes(under="#edf1f5")
    image = axis.pcolormesh(x, y, mesh.refractive_index, cmap=colors, vmin=lower, shading="nearest")
    axis.set(title=title, aspect="equal", xlabel="x (µm)", ylabel="y (µm)")
    figure.colorbar(image, ax=axis, label="Refractive index", shrink=0.76)
plt.show()

# %%
# Solve the local modes
modes = solver.solve()

# %%
# Inspect the first and last slices of this short taper. Check mode
# continuity before interpreting an apparent change in field shape.
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])

# %%
# The modes share the same boundary conditions. Inspect the coupling
# as their separation and physical radii decrease together.
modes.plot_normalized_coupling()

# %%
# Compare the coupling to the propagation-constant gap.
modes.plot_adiabatic()
