"""
Compare simulation grids at a core boundary
===========================================

A core can span just a few Cartesian samples. Use the same two-fiber
bundle, vacuum wavelength and output resolution for both grids. The
fitted example needs Python 3.12 or later, the SuPyMode FEM extra and FiberFusing 3.
"""

# %%
from dataclasses import replace
from importlib.util import find_spec
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, ureg
from SuPyMode.grid import FiniteDifference, FiniteElement

bundle = FiberBundle.linear(
    fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
    scale=0.15, pitch_scale=0.15, core_scale=0.15,
)
solver = ModeSolver(
    cross_section=bundle, wavelength=1550 * ureg.nanometer,
    boundaries=[Boundaries()], grid=FiniteDifference(resolution=81),
    n_modes=2, n_extra_candidates=2, auto_label=False,
    n_slices=3, slice_algorithm="linear", inverse_taper_ratio_end=0.97,
)

# %%
# Compare the Cartesian samples with the fitted triangle edges.
solver.build_grid().plot(show_grid=True)

# %%
available = find_spec("OptiFEM") is not None
if available:
    grid = FiniteElement(
        minimum_element_size=1 * ureg.micrometer,
        maximum_element_size=4 * ureg.micrometer,
        boundary_tolerance=10 * ureg.nanometer,
        field_refinement_steps=1,
    )
    fitted = replace(solver, grid=grid)
    initial = fitted.build_grid()
    initial.plot(show_grid=True)
else:
    print("Install SuPyMode[fem] on Python 3.12 or later for fitted grids.")

# %%
# The field refinement pass splits triangles after the first solves.
if available:
    modes = fitted.solve()
    print("Triangles before and after refinement", initial.n_elements, modes.grid.n_elements)
    modes.plot_geometry(show_grid=True)

# %%
# Open ``modes.grid.plot_interactive()`` to zoom in and toggle grid lines.
# See :doc:`/gallery/numerics/plot_convergence` for a refinement study.
