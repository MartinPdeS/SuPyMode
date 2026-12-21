"""
Fit a triangular mesh to a three-fiber ring
===========================================

Follow the edges around the three small cores and the fused outer surface.
Here the triangles follow the material polygons directly. Install
``SuPyMode[fem]`` on Python 3.12 or later to run this example.
"""

# %%
from importlib.util import find_spec
from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, ureg
from SuPyMode.grid import FiniteElement

ring = FiberBundle.circular(
    fiber=Fiber.from_catalog(name="SMF28"), count=3, fusion_degree=0.4,
    scale=0.15, pitch_scale=0.15, core_scale=0.15,
)
grid = FiniteElement(
    minimum_element_size=1 * ureg.micrometer, maximum_element_size=5 * ureg.micrometer,
    boundary_tolerance=10 * ureg.nanometer, padding=3 * ureg.micrometer,
)
solver = ModeSolver(
    cross_section=ring, wavelength=1550 * ureg.nanometer, grid=grid,
    boundaries=[Boundaries()], n_modes=3, n_extra_candidates=3, auto_label=False,
    n_slices=3, slice_algorithm="linear", inverse_taper_ratio_end=0.97,
)

# %%
# Inspect the actual solver mesh. The larger triangles occupy the
# uniform glass and the air outside the ring.
available = find_spec("OptiFEM") is not None
if available:
    modes = solver.solve()
    modes.plot_geometry(show_grid=True)
else:
    print("Install SuPyMode[fem] to solve the fitted ring.")

# %%
# To zoom into a single core, run ``modes.grid.plot_interactive()`` and
# drag a box around it. Click **Grid** in the legend to hide the edges.

# %%
# Compare the three supermodes at the start and end of the taper.
if available:
    modes.plot_field(slice_list=[0, -1])
