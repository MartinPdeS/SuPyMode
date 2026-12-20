"""
Seven fibers with two index profiles
====================================

Combine SMF28 and DCF1300S fibers in a circular arrangement. Inspect the positions before solving the full cross-section.
"""

# %%
import matplotlib.pyplot as plt
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, DomainAlignment, TransverseStructure, StructureType, CrossSection
from FiberFusing.fiber import FiberLoader
from PyOptik import material

# %%
# Creating the fiber list for mesh
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# In this example we want to simulate a single fiber at wavelength 1550 nm.
fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer

# %%
# Set the material indices and dimensions
clad_refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength

clad_structure = TransverseStructure()

clad_structure.add_structure(
    structure_type=StructureType.CIRCULAR,
    number_of_fibers=7,
    fusion_degree=0.3,
    fiber_radius=(62.5 * ureg.micrometer).m_as("meter"),
)

clad_structure.refractive_index = clad_refractive_index

fiber_list = [
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[0],
    ),
    fiber_loader.load_fiber(
        "SMF28",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[1],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[2],
    ),
    fiber_loader.load_fiber(
        "SMF28",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[3],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[4],
    ),
    fiber_loader.load_fiber(
        "DCF1300S_33",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[5],
    ),
    fiber_loader.load_fiber(
        "SMF28",
        clad_refractive_index=clad_refractive_index,
        position=clad_structure.cores[6],
    ),
]

# %%
# Choose boundary conditions
boundaries = [Boundaries()]

# %%
# Configure the finite-difference grid
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        cladding=clad_structure,
        x_bounds=DomainAlignment.CENTERING,
        y_bounds=DomainAlignment.CENTERING,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=80),
    boundaries=boundaries,
    # A short illustrative sweep. Refine both grids before using coupling values.
    slice_algorithm="adaptive",
    n_slices=5,
    adaptive_max_slices=25,
    inverse_taper_ratio_end=0.97,
    n_modes=4,
    n_extra_candidates=3,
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
