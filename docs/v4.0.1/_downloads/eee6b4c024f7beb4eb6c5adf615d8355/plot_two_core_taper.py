"""
Supermodes of a two-core fiber taper
====================================

Start with two fused SMF28 fibers scaled to 15% of catalog size.
The final slice is 97% of the starting transverse size.
"""

from FiberFusing import Fiber, FiberBundle
from SuPyMode import Boundaries, ModeSolver, ureg
from SuPyMode.grid import FiniteDifference

bundle = FiberBundle.linear(
    fiber=Fiber.from_catalog(name="SMF28"), count=2, fusion_degree=0.4,
    scale=0.15, pitch_scale=0.15, core_scale=0.15,
)
modes = ModeSolver(
    cross_section=bundle, wavelength=1550 * ureg.nanometer,
    grid=FiniteDifference(resolution=81), boundaries=[Boundaries()],
    n_modes=2, inverse_taper_ratio_end=0.97, auto_label=False,
).solve()

# %%
modes.plot_geometry(show_grid=True)

# %%
modes.plot_field(slice_list=[0, -1])

# %%
modes.plot_index()
