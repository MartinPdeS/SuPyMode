"""
Launch one mode into a three-fiber capillary
============================================

Propagate a unit launch in a three-mode basis and follow the fraction of power in each mode.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
import matplotlib.pyplot as plt
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import Taper, ModeSolver, Boundaries, DomainAlignment, TransverseStructure, StructureType, CrossSection
from FiberFusing.fiber import FiberLoader

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer

clad_refractive_index = 1.4444

# %%
# Set the material indices and dimensions
clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=3,
    fusion_degree=0.3,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = clad_refractive_index

fiber_list = [
    fiber_loader.load_fiber(
        "DCF1300S_20",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[0],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_26",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[1],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[2],
    ),
]

capillary_tube = TransverseStructure()

capillary_tube.add_center_fiber(
    fiber_radius=(150 * ureg.micrometer).m_as("meter"),
)

capillary_tube.refractive_index = clad_structure.refractive_index - 15e-3

# %%
# Configure the finite-difference grid
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        cladding=clad_structure,
        capillary=capillary_tube,
        x_bounds=DomainAlignment.CENTERING,
        y_bounds=DomainAlignment.CENTERING,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=61),
    boundaries=[
        Boundaries()
    ],
    # A short illustrative sweep. Refine both grids before using coupling values.
    slice_algorithm="adaptive",
    n_slices=5,
    adaptive_max_slices=25,
    inverse_taper_ratio_end=0.97,
    n_modes=3,
    n_extra_candidates=6,
    auto_label=False,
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

profile = Taper(initial_radius=62.5 * ureg.micrometer, symmetric=False, add_end_of_taper_section=False)

# %%
# Keep the entire propagation path inside the solved scale interval.
profile.add_taper_segment(
    alpha=0, initial_heating_length=0.1 * ureg.millimeter, stretching_length=0.005 * ureg.millimeter
)

profile.initialize()

propagation = modes.propagate(
    add_coupling=True, taper=profile, initial_amplitude=[1, 0, 0]
)

# %%
# Inspect the individual powers and verify conservation of launch power.
print("Largest power drift", abs(propagation.total_power - 1).max())
propagation.plot_power()
plt.show()
