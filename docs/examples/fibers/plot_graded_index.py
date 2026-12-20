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

fiber = GenericFiber()
fiber.create_and_add_new_structure(name="cladding", refractive_index=1.445, radius=62.5 * ureg.micrometer)
gradient = GradedIndex(inside=1.448, outside=1.445)
fiber.create_and_add_new_structure(name="core", refractive_index=gradient, radius=8 * ureg.micrometer)
bounds = numpy.array([-70, 0]) * ureg.micrometer
solver = ModeSolver(
    cross_section=CrossSection(fibers=[fiber], x_bounds=bounds, y_bounds=bounds),
    boundaries=[Boundaries(right=BoundaryValue.SYMMETRIC, top=BoundaryValue.SYMMETRIC)],
    wavelength=1550 * ureg.nanometer, grid=FiniteDifference(resolution=81),
    inverse_taper_ratio_end=0.97, n_slices=5, adaptive_max_slices=25, n_extra_candidates=2,
)

# %%
mesh = solver.build_grid()
mesh.plot(show_grid=False)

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
solver.solve().plot_field(slice_list=[0, -1])
