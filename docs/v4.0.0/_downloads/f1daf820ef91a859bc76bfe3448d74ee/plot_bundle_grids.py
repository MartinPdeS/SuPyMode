"""
Compare simulation grids at a core boundary
===========================================

A core can span just a few Cartesian samples. Use the same two-fiber
bundle, vacuum wavelength and output resolution for both grids. The
fitted example needs Python 3.12 or later, the SuPyMode FEM extra and FiberFusing 3.
"""

# %%
# All three scale factors refer to the catalog dimensions. The subsequent
# taper starts at this reduced size.
from dataclasses import replace
from importlib.util import find_spec
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle
import numpy as np
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, Convergence, ModeSolver, ReducedBasis, ureg
from SuPyMode.grid import FiniteDifference, FiniteElement

bundle = FiberBundle.linear(
    fiber=Fiber.from_catalog(name="SMF28"),
    count=2,
    fusion_degree=0.4,
    scale=0.15,
    pitch_scale=0.15,
    core_scale=0.15,
)
solver = ModeSolver(
    cross_section=bundle,
    wavelength=1550 * ureg.nanometer,
    boundaries=[Boundaries()],
    grid=FiniteDifference(resolution=81),
    n_modes=2,
    n_extra_candidates=2,
    auto_label=False,
    slice_algorithm="linear",
    n_slices=3,
    inverse_taper_ratio_end=0.97,
)
cartesian = solver.build_grid()
print("Cartesian samples (y, x)", cartesian.refractive_index.shape)

# %%
# Inspect the whole bundle before solving. The grid lines pass through
# the sample coordinates. The display colors cover the surrounding cells.
cartesian.plot(show_grid=True)

# %%
# Zoom in on the left core. The dashed circle comes from the physical
# semiaxes in metres. The colors share one index scale. The Cartesian
# samples average relative permittivity over each cell, whereas each
# fitted triangle carries a single material index.
fitted_available = find_spec("OptiFEM") is not None
if fitted_available:
    fitted_solver = replace(solver, grid=FiniteElement(resolution=81, refinement_levels=1, field_refinement_steps=1))
    initial = fitted_solver.build_grid()
    regions = bundle.material_regions(wavelength=solver.wavelength)
    core = next(region for region in regions if region.name == "0:core")
    x, y, radius, _ = np.array(core.ellipse) * 1e6
    colors = dict(cmap="Blues", vmin=regions[1].index, vmax=core.index)
    figure, axes = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
    axes[0].pcolormesh(cartesian.x * 1e6, cartesian.y * 1e6, cartesian.refractive_index, shading="nearest", **colors)
    image = axes[1].tripcolor(*(initial.points * 1e6).T, initial.cells[:, :3], facecolors=initial.element_index, **colors)
    for axis, mesh, title in zip(axes, (cartesian, initial), ("Finite differences", "Fitted finite elements"), strict=True):
        axis.add_collection(LineCollection(mesh.segments() * 1e6, colors="#566777", linewidths=0.55))
        axis.add_patch(Circle((x, y), radius, fill=False, lw=1.6, ec="#ed7627", ls="--"))
        axis.set(title=title, xlim=(x - 1.6, x + 1.6), ylim=(y - 1.6, y + 1.6), aspect="equal", xlabel="x (µm)")
    axes[0].set_ylabel("y (µm)")
    figure.colorbar(image, ax=axes, label="Refractive index", shrink=0.8)
    figure.suptitle("SMF28 core at 1550 nm   ·   dashed circle shows the physical boundary")
    plt.show()
else:
    print("Install SuPyMode[fem] on Python 3.12 or later to run the fitted comparison.")

# %%
# Inspect the final grid
# ----------------------
# The preview includes geometric refinement. One additional pass uses
# the computed fields to select triangles for subdivision. Inspect the
# solved grid to see those changes. The Cartesian output shape stays fixed.
if fitted_available:
    modes = fitted_solver.solve()
    print("Triangles before and after the field pass", initial.n_elements, modes.grid.n_elements)
    print("Exported map (y, x)", modes.grid.refractive_index.shape)
    print("First mode effective index at the input", modes[0].index.data[0])
    modes.plot_geometry(show_grid=True)

# %%
# Choose physical spacing and check successive meshes
# ----------------------------------------------------
# Keep the exported map fixed. Halve the physical targets until the largest
# change in each requested quantity passes or the refinement budget runs out.
# This short demonstration requires one passing step. For production runs,
# use two or more and check padding independently.
if fitted_available:
    physical = FiniteElement(
        resolution=81,
        minimum_element_size=1 * ureg.micrometer,
        maximum_element_size=4 * ureg.micrometer,
        boundary_tolerance=10 * ureg.nanometer,
    )
    targets = Convergence(effective_index=1e-5, mode_splitting=1e-6, consecutive=1, max_refinements=2)
    sweep = replace(solver, grid=physical, n_slices=11, auto_convergence=targets, reduction=ReducedBasis())
    result = sweep.solve()
    settings = result.solve_settings
    print("Targets met", settings["converged"])
    for step in settings["convergence_history"]:
        print(step["nodes"], step["changes"])
    print("Full and reduced solves on the final mesh", settings["full_solves"], settings["reduced_solves"])

# %%
# If the targets are missed, inspect each change separately. The effective
# index can stabilize while the splitting still exceeds its tolerance.
# Increase the refinement budget before relying on that splitting.
#
# Explore the geometry, fields and tracking
# -----------------------------------------
# Call figure.show() in a notebook or figure.write_html("mesh.html") to
# save a standalone view. Zoom into a core and toggle the grid in the legend.
# Use the field slider to follow the first mode. A drop in individual overlap
# with a stable subspace can indicate a rotation within a mode group.
if fitted_available:
    figure = result.grid.plot_interactive(show=False)
    field = result.plot_field_interactive(mode=0, show=False)
    tracking = result.plot_tracking_interactive(show=False)
