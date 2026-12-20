"""
Resolve a graded-index core
===========================

Inspect the radial variation inside an 8 µm core and compare the even modes of the fiber.
"""

# sphinx_gallery_thumbnail_number = 2

# %%
import matplotlib.pyplot as plt
import numpy
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, CrossSection
from SuPyMode.cross_section import GenericFiber, GradedIndex

wavelength = 1550 * ureg.nanometer

# %%
# Set the material indices and dimensions

fiber = GenericFiber()

fiber.create_and_add_new_structure(
    name="cladding", refractive_index=1.4450, radius=(62.5 * ureg.micrometer).m_as("meter")
)

graded_index = GradedIndex(inside=1.4480, outside=1.4450)

fiber.create_and_add_new_structure(
    name="core", refractive_index=graded_index, radius=(8 * ureg.micrometer).m_as("meter")
)

# %%
# Choose boundary conditions
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC),
]

# %%
# Configure the finite-difference grid
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=[fiber],
        x_bounds=numpy.array([-70, 0]) * ureg.micrometer,
        y_bounds=numpy.array([-70, 0]) * ureg.micrometer,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=81),
    boundaries=boundaries,
    # A short illustrative sweep. Refine both grids before using coupling values.
    slice_algorithm="adaptive",
    n_slices=5,
    adaptive_max_slices=25,
    inverse_taper_ratio_end=0.97,
    n_modes=4,
    n_extra_candidates=2,
    auto_label=True,
)

# %%
# Inspect the rasterized index
# ----------------------------
# The raster covers the symmetry domain. Reflected fields can extend beyond it.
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
# Magnify the index contrast along the symmetry plane. The full color
# scale above includes air and can hide the small variation in the core.
inside = mesh.x >= -12e-6
figure, axis = plt.subplots(figsize=(6, 3.2), layout="constrained")
axis.plot(mesh.x[inside] * 1e6, mesh.refractive_index[-1, inside], "o-", color="#077d80")
axis.axvline(-8, color="#b65321", linestyle="--", label="Core edge")
axis.set(xlabel="x (µm)", ylabel="Refractive index", title="Index along y = 0")
axis.legend()
plt.show()

# %%
# Solve the local modes
modes = solver.solve()

# %%
# Inspect the first and last slices of this short taper. Check mode
# continuity before interpreting an apparent change in field shape.
print("Weak mode matches", len(modes.weak_mode_matches))
modes.plot_field(slice_list=[0, -1])
