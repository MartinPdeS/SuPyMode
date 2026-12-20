"""
Effective index: DCF1300S
=========================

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
from PyFiberModes import LP01
from PyFiberModes.fiber import load_fiber
import matplotlib.pyplot as plt

fiber_loader = FiberLoader()
wavelength = 1550 * ureg.nanometer
fiber_name = "DCF1300S_33"

# %%
# Set the material indices and dimensions
fiber_list = [
    fiber_loader.load_fiber(
        fiber_name,
        clad_refractive_index=material("SiO2").compute_refractive_index(wavelength.m_as("meter")),
    )  # Refractive index of silica at the specified wavelength
]

# %%
# Choose boundary conditions
boundaries = [
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.SYMMETRIC),
    Boundaries(right=BoundaryValue.SYMMETRIC, bottom=BoundaryValue.ANTI_SYMMETRIC),
]

# %%
# Configure the finite-difference grid
solver = ModeSolver(
    cross_section=CrossSection(
        fibers=fiber_list,
        x_bounds=DomainAlignment.LEFT,
        y_bounds=DomainAlignment.TOP,
        air_padding_factor=1.3,
    ),
    wavelength=wavelength,
    grid=FiniteDifference(resolution=80),
    boundaries=boundaries,
    n_modes=3,
    n_extra_candidates=4,
    auto_label=True,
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

# %%
# Plotting the field distribution
modes.plot("field")

itr_list = modes.model_parameters.itr_list

# %%
# Compute the reference at the same inverse taper ratios.
dcf_fiber = load_fiber(fiber_name=fiber_name, wavelength=wavelength, add_air_layer=True)

# %%
# Preparing the figure
figure, ax = plt.subplots(1, 1)
ax.set(
    xlabel="Inverse taper ratio",
    ylabel="Effective index",
)

pyfibermodes_mode = LP01
supymode_mode = modes.by_label("LP01")

analytical = numpy.empty(itr_list.shape)
for idx, itr in enumerate(itr_list):
    _fiber = dcf_fiber.scale(factor=itr)
    analytical[idx] = _fiber.get_effective_index(mode=pyfibermodes_mode).m_as("dimensionless")

ax.plot(
    itr_list,
    analytical,
    label=str(pyfibermodes_mode) + ": PyFiberModes",
    linestyle="-",
    linewidth=2,
    color="red",
)

ax.scatter(
    itr_list,
    supymode_mode.index.data,
    label="LP01 · SuPyMode",
    color="black",
    s=16,
    linestyle="-",
)

ax.legend()

plt.show()
