"""
How many samples span a core?
=============================

Rasterization assigns a refractive index to each location on a Cartesian
grid. Keep the physical domain fixed and change only the spacing. The
dashed circles below show the specified core radius at 1550 nm.
"""

# %%
# Define a step-index core in a uniform background. The outer edge of
# this 32 µm window is a computational boundary inside the cladding.
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from SuPyMode import Boundaries, CrossSection, ModeSolver, ureg
from SuPyMode.cross_section import GenericFiber
from SuPyMode.grid import FiniteDifference

radius = 4.5 * ureg.micrometer
fiber = GenericFiber(position=(0.0, 0.0))
fiber.create_and_add_new_structure(name="core", radius=radius.m_as("meter"), refractive_index=1.453)
bounds = np.array([-16, 16]) * ureg.micrometer
section = CrossSection(fibers=[fiber], background_index=1.444, x_bounds=bounds, y_bounds=bounds)

# %%
# Preview the samples without solving any modes. The array has one row
# per y coordinate and one column per x coordinate. The same color
# limits and physical window make the stair steps directly comparable.
figure, axes = plt.subplots(1, 3, figsize=(10, 3.6), layout="constrained", sharey=True)
for axis, resolution in zip(axes, (17, 33, 97), strict=True):
    solver = ModeSolver(cross_section=section, wavelength=1550 * ureg.nanometer,
                        boundaries=[Boundaries()], grid=FiniteDifference(resolution=resolution))
    mesh = solver.build_grid()
    x = mesh.x * 1e6
    y = mesh.y * 1e6
    image = axis.pcolormesh(x, y, mesh.refractive_index, cmap="Blues", shading="nearest", vmin=1.444, vmax=1.453)
    axis.add_patch(Circle((0, 0), radius.m_as("micrometer"), fill=False, lw=1.6, ls="--", ec="#ed7627"))
    axis.set(xlim=(-7, 7), ylim=(-7, 7), aspect="equal", xlabel="x (µm)",
             title=f"{len(x)} × {len(y)} samples\nΔx = {x[1] - x[0]:.2f} µm")
axes[0].set_ylabel("y (µm)")
figure.colorbar(image, ax=axes, label="Refractive index", shrink=0.76)
plt.show()

# %%
# The apparent edge depends on the sample positions. A smooth-looking
# circle alone cannot establish accuracy. Next, check the change in
# :doc:`mode splitting </gallery/numerics/plot_convergence>` or
# :doc:`fit triangles to the interface </gallery/workflow/plot_bundle_grids>`.
