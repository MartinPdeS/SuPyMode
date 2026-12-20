"""
Multimode effective-index comparison
====================================

Compare matched mode labels at 1550 nm with the PyFiberModes 1.2 reference.
Check grid and boundary sensitivity before interpreting a discrepancy.
"""

# %%
# Imports
# ~~~~~~~
import numpy
from SuPyMode.grid import FiniteDifference
from SuPyMode import ureg
from SuPyMode import ModeSolver, Boundaries, BoundaryValue, DomainAlignment, CrossSection
from FiberFusing.fiber import FiberLoader
from PyOptik import material
import PyFiberModes
from PyFiberModes.fiber import load_fiber
import matplotlib.pyplot as plt

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer
fiber_name = "test_multimode_fiber"

clad_refractive_index = material("SiO2").compute_refractive_index(
    wavelength.m_as("meter")
)  # Refractive index of silica at the specified wavelength

# %%
# Set the material indices and dimensions
fiber = fiber_loader.load_fiber(
    fiber_name, clad_refractive_index=clad_refractive_index, remove_cladding=False
)
fiber_list = [fiber]

# %%
# Choose boundary conditions
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.SYMMETRIC),
]

# %%
# Configure the finite-difference grid
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.TOP,
        air_padding_factor=2.0,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=101),
    boundaries=boundaries,
    n_modes=7,
    n_extra_candidates=6,
    auto_label=False,
    inverse_taper_ratio_end=0.85,
    slice_algorithm="adaptive",
    n_slices=9,
    adaptive_max_slices=49,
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
# Solve the local modes
modes = solver.solve()

# Label only the radial modes identified below for this geometry and grid.
# Their fields have zero, one and two circular nodes respectively.
# Recheck these positions if the fiber, boundary conditions or grid change.
modes[0].label = "LP01"
modes[2].label = "LP02"
modes[5].label = "LP03"

# %%
# Inspect the nodal rings. Angular lobes indicate a different mode family.
modes.plot_field(mode_of_interest=[modes[0], modes[2], modes[5]], slice_list=[0, -1])

itr_list = modes.model_parameters.itr_list

# %%
# Compute the reference at the same inverse taper ratios.
initial_fiber = load_fiber(
    fiber_name=fiber_name, wavelength=wavelength, add_air_layer=False
)

# %%
# Preparing the figure
figure, (ax, residual) = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True, layout="constrained")

ax.set_ylabel("Effective index")
residual.set(xlabel="Inverse taper ratio", ylabel="SuPyMode − PyFiberModes")

for idx, mode in enumerate(["LP01", "LP02", "LP03"]):
    color = f"C{idx}"

    supymode_mode = modes.by_label(mode)
    ax.scatter(
        itr_list,
        supymode_mode.index.data,
        label=mode + " (SuPyMode)",
        color=color,
        s=22,
        linestyle="-",
    )

    analytical = numpy.empty(itr_list.shape)
    for position, ratio in enumerate(itr_list):
        tapered_fiber = initial_fiber.scale(factor=ratio)
        analytical[position] = tapered_fiber.get_effective_index(mode=getattr(PyFiberModes, mode)).m_as("dimensionless")

    residual.plot(itr_list, supymode_mode.index.data - analytical, "o-", color=color, label=mode)
    ax.plot(
        itr_list,
        analytical,
        label=str(mode) + " (Analytical)",
        linestyle="-",
        linewidth=2,
        color=color,
    )

ax.legend(ncols=2, fontsize=8, loc="center left", bbox_to_anchor=(1, 0.5))
residual.axhline(0, color="0.5", ls="--")
residual.legend(loc="center left", bbox_to_anchor=(1, 0.5))
plt.show()
